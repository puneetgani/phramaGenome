"""Fetch pharmacogene regions for selected 1000 Genomes high-coverage samples.

Streams only the needed regions (PharmCAT regions + each panel gene +/- flank) from the
NYGC 30x GRCh38 phased panel over HTTPS, so no whole-genome download is needed.

  python scripts/fetch_1kg.py HG03009 NA20845 ... -o data/1kg/south_asian.vcf.gz
"""
import argparse
import sys
from collections import defaultdict
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pgx import config, regions  # noqa: E402

BASE = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
        "working/20220422_3202_phased_SNV_INDEL_SV/")


def url(chrom):
    suffix = "v2.vcf.gz" if chrom == "chrX" else "vcf.gz"
    return f"{BASE}1kGP_high_coverage_Illumina.{chrom}.filtered.SNV_INDEL_SV_phased_panel.{suffix}"


def wanted_regions():
    """Merged {chrom: [(start, end)]} covering PharmCAT regions and gene windows."""
    iv = defaultdict(list)
    for line in (config.CACHE / "pharmcat_regions.bed").read_text().splitlines():
        c, s, e = line.split("\t")[:3]
        iv[c].append((int(s), int(e)))
    for g in regions.gene_coordinates().values():
        iv[g["chrom"]].append((max(0, g["start"] - config.FLANK_BP), g["end"] + config.FLANK_BP))
    merged = {}
    for c, spans in iv.items():
        spans.sort()
        out = [list(spans[0])]
        for s, e in spans[1:]:
            if s <= out[-1][1]:
                out[-1][1] = max(out[-1][1], e)
            else:
                out.append([s, e])
        merged[c] = out
    return merged


def chrom_key(c):
    c = c.removeprefix("chr")
    return (0, int(c)) if c.isdigit() else (1, c)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("samples", nargs="+")
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()

    regs = wanted_regions()
    out_path = Path(a.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    chroms = sorted(regs, key=chrom_key)
    files = {}
    for chrom in chroms:
        files[chrom] = pysam.VariantFile(url(chrom))
        files[chrom].subset_samples(a.samples)
    # chrX declares extra INFO fields (AC_Hemi*), so merge every per-chromosome header
    header = files[chroms[0]].header.copy()
    for vf in files.values():
        header.merge(vf.header)
    writer = pysam.VariantFile(str(out_path), "wz", header=header)
    for chrom in chroms:
        vf = files[chrom]
        seen, n = set(), 0
        for s, e in regs[chrom]:
            for rec in vf.fetch(chrom, s, e):
                key = (rec.pos, rec.ref, rec.alts)
                if key in seen:
                    continue
                seen.add(key)
                rec.translate(header)
                writer.write(rec)
                n += 1
        print(f"  {chrom}: {n} records from {len(regs[chrom])} regions", flush=True)
        vf.close()
    writer.close()
    pysam.tabix_index(str(out_path), preset="vcf", force=True)
    print(f"wrote {out_path}")


if __name__ == "__main__":
    main()
