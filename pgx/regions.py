"""Gene coordinates, region extraction from the VCF, and population-frequency annotation."""
import json
import time

import pandas as pd
import pysam
import requests

from . import config

ENSEMBL = "https://rest.ensembl.org"


def _get(url, json=None, headers=None):
    """GET (or POST when a JSON body is given) with retry on rate limits / server errors."""
    for attempt in range(5):
        if json is None:
            r = requests.get(url, headers=headers, timeout=120)
        else:
            r = requests.post(url, headers=headers, json=json, timeout=120)
        if r.status_code == 429 or r.status_code >= 500:
            time.sleep(float(r.headers.get("Retry-After", 2 ** attempt)))
            continue
        r.raise_for_status()
        return r.json()
    r.raise_for_status()


def gene_coordinates():
    """GRCh38 gene bodies from Ensembl, cached in data/cache/genes.json."""
    path = config.CACHE / "genes.json"
    if path.exists():
        return json.loads(path.read_text())
    out = {}
    for sym in config.GENES:
        d = _get(f"{ENSEMBL}/lookup/symbol/homo_sapiens/{sym}",
                 headers={"Content-Type": "application/json"})
        out[sym] = dict(chrom=f"chr{d['seq_region_name']}", start=d["start"], end=d["end"],
                        strand=d["strand"], gene_id=d["id"])
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=1))
    return out


def pharmcat_positions(positions_vcf):
    """(chrom, pos) set of every position used in a PharmCAT allele definition."""
    known = set()
    with pysam.VariantFile(str(positions_vcf)) as vf:
        for rec in vf:
            chrom = rec.chrom if rec.chrom.startswith("chr") else f"chr{rec.chrom}"
            for p in range(rec.pos, rec.pos + len(rec.ref)):
                known.add((chrom, p))
    return known


def extract_variants(vcf_path, genes, known, sample=None, flank=config.FLANK_BP):
    """Non-reference genotypes in each gene +/- flank that PharmCAT does not define."""
    rows = []
    with pysam.VariantFile(str(vcf_path)) as vf:
        sample = sample or list(vf.header.samples)[0]
        contig_style = "chr" if any(c.startswith("chr") for c in vf.header.contigs) else ""
        with pysam.TabixFile(str(vcf_path)) as tf:
            indexed = set(tf.contigs)
        for sym, g in genes.items():
            chrom = g["chrom"] if contig_style else g["chrom"].removeprefix("chr")
            if chrom not in indexed:  # e.g. chrX in a chr1-22 VCF
                continue
            for rec in vf.fetch(chrom, max(0, g["start"] - flank), g["end"] + flank):
                gt = rec.samples[sample].get("GT")
                if not gt or None in gt or set(gt) == {0}:
                    continue
                for ai in sorted({a for a in gt if a}):
                    alt = rec.alts[ai - 1]
                    if alt.startswith("<") or alt == "*":
                        continue
                    c = g["chrom"]
                    rows.append(dict(
                        gene=sym, chrom=c, pos=rec.pos, ref=rec.ref, alt=alt,
                        zygosity="hom" if gt.count(ai) == 2 else "het",
                        phased=bool(rec.samples[sample].phased),
                        in_gene_body=g["start"] <= rec.pos <= g["end"],
                        pharmcat_known=any((c, p) in known for p in range(rec.pos, rec.pos + len(rec.ref))),
                        rsid=rec.id,
                    ))
    df = pd.DataFrame(rows)
    df["variant_id"] = df.chrom + ":" + df.pos.astype(str) + ":" + df.ref + ">" + df.alt
    return df


def annotate_vep(df, batch=200):
    """gnomAD genome AF, rsID and most-severe consequence via Ensembl VEP REST (cached)."""
    path = config.CACHE / "vep.json"
    cache = json.loads(path.read_text()) if path.exists() else {}
    todo = [v for v in df.variant_id.unique() if v not in cache]
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        lines = []
        for v in chunk:
            chrom, pos, change = v.split(":")
            ref, alt = change.split(">")
            lines.append(f"{chrom.removeprefix('chr')} {pos} {v} {ref} {alt} . . .")
        res = _get(f"{ENSEMBL}/vep/homo_sapiens/region",
                   headers={"Content-Type": "application/json", "Accept": "application/json"},
                   json={"variants": lines, "af_gnomadg": 1, "canonical": 1})
        for r in res:
            af, rsid = None, None
            for cv in r.get("colocated_variants", []):
                if cv.get("id", "").startswith("rs"):
                    rsid = rsid or cv["id"]
                fr = cv.get("frequencies", {})
                for allele_freqs in fr.values():
                    if "gnomadg" in allele_freqs:
                        af = max(af or 0, allele_freqs["gnomadg"])
            cache[r["id"]] = dict(gnomad_af=af, vep_rsid=rsid,
                                  consequence=r.get("most_severe_consequence"))
        for v in chunk:  # VEP silently drops some inputs (e.g. ref mismatch)
            cache.setdefault(v, dict(gnomad_af=None, vep_rsid=None, consequence=None))
        path.write_text(json.dumps(cache))
        print(f"  VEP annotated {min(i + batch, len(todo))}/{len(todo)}")
    ann = pd.DataFrame.from_dict(cache, orient="index").rename_axis("variant_id").reset_index()
    return df.merge(ann, on="variant_id", how="left")


CODING = {"missense_variant", "stop_gained", "frameshift_variant", "inframe_insertion",
          "inframe_deletion", "start_lost", "stop_lost", "protein_altering_variant"}


def select_leftovers(df, rare_af=config.RARE_AF):
    """Rare (or absent from gnomAD) variants that PharmCAT does not interpret."""
    left = df[~df.pharmcat_known].copy()
    left["rare"] = left.gnomad_af.isna() | (left.gnomad_af < rare_af)
    left["coding"] = left.consequence.isin(CODING)
    return left[left.rare]
