"""Run the pipeline for several samples of one multi-sample VCF and summarise across them.

Calibration is done once (on the first sample, so the background is population-matched)
and reused for the rest.

  python scripts/run_cohort.py data/1kg/south_asian_pgx.vcf.gz --pop-file data/1kg/samples_ped_population.txt \
      --out results/1kg HG03009 NA20845 HG03713 HG01583 HG03643
"""
import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
POP_NAMES = {"BEB": "Bengali", "GIH": "Gujarati", "ITU": "Telugu", "PJL": "Punjabi", "STU": "Sri Lankan Tamil"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("vcf")
    ap.add_argument("samples", nargs="+")
    ap.add_argument("--out", default="results/cohort")
    ap.add_argument("--pop-file", help="1000 Genomes ped/population table")
    ap.add_argument("--absent-to-ref", action="store_true")
    a = ap.parse_args()

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    calib_dir = out / a.samples[0] / "calibration"
    for i, s in enumerate(a.samples):
        cmd = [sys.executable, "-u", str(ROOT / "run_pipeline.py"), a.vcf, "--sample", s, "--out", str(out / s)]
        if a.absent_to_ref:
            cmd.append("--absent-to-ref")
        if i:
            cmd += ["--calibration", str(calib_dir)]
        print(f"=== {s} ({i + 1}/{len(a.samples)})", flush=True)
        with open(out / f"{s}.log", "w") as log:
            subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT, cwd=ROOT)

    pops = {}
    if a.pop_file:
        ped = pd.read_csv(a.pop_file, sep=r"\s+")
        pops = dict(zip(ped.SampleID, ped.Population))

    genes, variants = [], []
    for s in a.samples:
        g = pd.read_csv(out / s / "gene_summary.tsv", sep="\t").assign(sample=s, population=pops.get(s, ""))
        v = pd.read_csv(out / s / "scored_leftovers.tsv", sep="\t").assign(sample=s, population=pops.get(s, ""))
        genes.append(g)
        variants.append(v)
    genes, variants = pd.concat(genes), pd.concat(variants)
    genes.to_csv(out / "cohort_gene_summary.tsv", sep="\t", index=False)
    variants.to_csv(out / "cohort_scored_leftovers.tsv", sep="\t", index=False)

    label = lambda s: f"{s} ({POP_NAMES.get(pops.get(s), pops.get(s, ''))})"
    pheno = genes.pivot(index="gene", columns="sample", values="phenotype")[a.samples].rename(columns=label)
    dip = genes.pivot(index="gene", columns="sample", values="diplotype")[a.samples].rename(columns=label)
    tiers = genes[genes.scored_panel].pivot(index="gene", columns="sample", values="tier")[a.samples].rename(columns=label)
    pheno.to_csv(out / "cohort_phenotypes.tsv", sep="\t")
    dip.to_csv(out / "cohort_diplotypes.tsv", sep="\t")
    tiers.to_csv(out / "cohort_tiers.tsv", sep="\t")

    per_sample = variants.groupby("sample").agg(
        rare_leftovers=("variant_id", "size"),
        novel=("gnomad_af", lambda x: int(x.isna().sum())),
        weak_flags=("flag_strength", lambda x: int((x == "weak").sum())),
        strong_flags=("flag_strength", lambda x: int((x == "strong").sum())),
    ).reindex(a.samples)
    per_sample.index = [label(s) for s in per_sample.index]
    per_sample.to_csv(out / "cohort_flag_counts.tsv", sep="\t")

    pd.set_option("display.width", 250, "display.max_colwidth", 34)
    print("\nDiplotypes\n", dip.to_string())
    print("\nPhenotypes\n", pheno.to_string())
    print("\nAlphaGenome tiers\n", tiers.to_string())
    print("\nRare leftovers and flags\n", per_sample.to_string())
    strong = variants[variants.flag_strength == "strong"]
    if len(strong):
        print("\nStrong flags\n", strong[["sample", "gene", "variant_id", "vep_rsid", "consequence", "gnomad_af",
                                          "splice_site", "splice_junction", "flagged_by", "predicted_direction"]].to_string())


if __name__ == "__main__":
    main()
