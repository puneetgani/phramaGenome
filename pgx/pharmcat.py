"""Run PharmCAT in Docker and parse its phenotype output."""
import json
import re
import shutil
import subprocess
from pathlib import Path

from . import config


def _docker(args, mount):
    cmd = ["docker", "run", "--rm", "-v", f"{mount}:/data", config.PHARMCAT_IMAGE, *args]
    print("  $", " ".join(cmd))
    subprocess.run(cmd, check=True)


def positions_vcf():
    """Copy PharmCAT's allele-definition positions VCF out of the image (once)."""
    dest = config.CACHE / "pharmcat_positions.vcf.bgz"
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        _docker(["sh", "-c", "cp /pharmcat/pharmcat_positions.vcf.bgz* /data/"], dest.parent)
    return dest


def run(vcf, outdir, sample=None, outside_calls=None, absent_to_ref=False, cyp2d6_research=False):
    """pharmcat_pipeline on `vcf`; returns the path of the *.phenotype.json it writes.

    Everything is mounted from the project root so relative paths work inside the container.
    Outside calls (e.g. CYP2D6 from Cyrius) are picked up by PharmCAT from
    `<base>.outside.tsv` in the output directory, so they are staged there.
    """
    vcf, outdir = Path(vcf).resolve(), Path(outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    base = sample or vcf.name.split(".")[0]
    rel = lambda p: "/data/" + str(p.relative_to(config.ROOT))
    args = ["pharmcat_pipeline", rel(vcf), "-o", rel(outdir), "-bf", base,
            "-reporterJson", "-reporterHtml"]
    if sample:
        args += ["-s", sample]
    if absent_to_ref:
        args.append("--absent-to-ref")
    if cyp2d6_research:
        args += ["-research", "cyp2d6"]
    if outside_calls:
        shutil.copy2(outside_calls, outdir / f"{base}.outside.tsv")
    _docker(args, config.ROOT)
    found = sorted(outdir.glob("*.phenotype.json"))
    if not found:
        raise FileNotFoundError(f"PharmCAT wrote no phenotype.json in {outdir}")
    return found[0]


_REDUCED = re.compile(r"poor|intermediate|decreased|low", re.I)
_INCREASED = re.compile(r"rapid|ultrarapid|increased", re.I)
_NORMAL = re.compile(r"^normal", re.I)


def function_class(phenotypes):
    """Map PharmCAT phenotype strings onto reduced / normal / increased / other / unknown."""
    text = " ".join(phenotypes)
    if not phenotypes or re.search(r"indeterminate|no result|n/a|unknown", text, re.I):
        return "unknown"
    if _REDUCED.search(text):
        return "reduced"
    if _INCREASED.search(text):
        return "increased"
    if _NORMAL.search(text):
        return "normal"
    return "other"


def parse_phenotypes(path, vcf_contigs=None):
    """One row per gene: diplotype(s), phenotype(s), activity score, call source.

    Genes on chromosomes absent from the input VCF are marked not assessable, because
    --absent-to-ref would otherwise silently call them reference (e.g. G6PD on chrX).
    """
    reports = json.loads(Path(path).read_text()).get("geneReports", {})
    # PharmCAT 3.x: {gene: report}; 2.x: {source: {gene: report}}
    if reports and "geneSymbol" not in next(iter(reports.values())):
        reports = {g: r for per_source in reports.values() for g, r in per_source.items()}
    rows = {}
    for sym, rep in reports.items():
        dips = rep.get("recommendationDiplotypes") or rep.get("sourceDiplotypes") or []
        labels, phenos, scores = [], [], []
        for d in dips:
            labels.append(d.get("label") or "/".join(
                (d.get(k) or {}).get("name", "?") for k in ("allele1", "allele2")))
            phenos += d.get("phenotypes") or []
            if d.get("activityScore") not in (None, "n/a"):
                scores.append(str(d["activityScore"]))
        phenos = [p for p in dict.fromkeys(phenos) if p]
        rows[sym] = dict(gene=sym,
                         diplotype="; ".join(dict.fromkeys(labels)) or "not called",
                         phenotype="; ".join(phenos) or "n/a",
                         activity_score="; ".join(scores),
                         call_source=rep.get("callSource", ""),
                         uncalled_haplotypes=len(rep.get("uncalledHaplotypes") or []),
                         function=function_class(phenos))
        chrom = rep.get("chr")
        if vcf_contigs is not None and chrom and chrom not in vcf_contigs:
            rows[sym].update(diplotype="not assessable", phenotype=f"{chrom} absent from input VCF",
                             activity_score="", function="unknown")
    return rows
