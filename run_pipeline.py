"""PharmCAT + AlphaGenome pipeline.

  python run_pipeline.py data/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz --sample HG001

Steps: PharmCAT baseline -> extract non-PharmCAT variants around each pharmacogene ->
gnomAD/VEP annotation -> rare filter -> AlphaGenome calibration + scoring -> merged report.
"""
import argparse
import json
import os
from pathlib import Path

import pysam

from pgx import calibrate, config, pharmcat, regions, report, scoring


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("vcf", help="GRCh38 VCF (bgzipped + tabix-indexed)")
    ap.add_argument("--sample", help="sample name in the VCF (default: first)")
    ap.add_argument("--outside-calls", help="PharmCAT outside-call TSV, e.g. a CYP2D6 call from Cyrius")
    ap.add_argument("--absent-to-ref", action="store_true",
                    help="treat PGx sites absent from the VCF as 0/0 (only for variant-only VCFs with known callable regions)")
    ap.add_argument("--cyp2d6-research", action="store_true", help="PharmCAT research-mode CYP2D6 call from VCF")
    ap.add_argument("--out", default=str(config.RESULTS), help="output directory")
    ap.add_argument("--skip-pharmcat", action="store_true", help="reuse an existing phenotype.json in --out")
    ap.add_argument("--calibration", help="reuse calibration from this directory instead of recalibrating")
    ap.add_argument("--max-variants", type=int, help="cap AlphaGenome calls (for a quick trial run)")
    a = ap.parse_args()

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    print("[1/6] PharmCAT")
    pc_dir = out / "pharmcat"
    if a.skip_pharmcat:
        pheno_json = next(pc_dir.glob("*.phenotype.json"))
    else:
        pheno_json = pharmcat.run(a.vcf, pc_dir, a.sample, a.outside_calls,
                                  a.absent_to_ref, a.cyp2d6_research)
    # contigs that actually hold records (the header often lists chrX/Y even when absent)
    with pysam.TabixFile(a.vcf) as tf:
        contigs = {c if c.startswith("chr") else f"chr{c}" for c in tf.contigs}
    phenotypes = pharmcat.parse_phenotypes(pheno_json, contigs)
    pharmcat_html = next(pc_dir.glob("*.report.html"), None)

    print("[2/6] Extract variants around pharmacogenes")
    genes = regions.gene_coordinates()
    known = regions.pharmcat_positions(pharmcat.positions_vcf())
    variants = regions.extract_variants(a.vcf, genes, known, a.sample)
    print(f"  {len(variants)} non-reference calls, {int(variants.pharmcat_known.sum())} at PharmCAT positions")

    print("[3/6] Annotate with gnomAD frequencies (Ensembl VEP)")
    annotated = regions.annotate_vep(variants)
    annotated.to_csv(out / "region_variants.tsv", sep="\t", index=False)
    leftovers = regions.select_leftovers(annotated)
    if a.max_variants:
        leftovers = leftovers.head(a.max_variants)
    print(f"  {len(leftovers)} rare leftover variants to score")

    print("[4/6] Calibrate AlphaGenome thresholds")
    scorer = scoring.Scorer()
    if a.calibration:
        calib, pos, neg = calibrate.load(a.calibration)
        print(f"  reusing calibration from {a.calibration}")
    else:
        calib, pos, neg = calibrate.run(scorer, annotated, out / "calibration")
    for s in calib["separation"]:
        det = f"  positives {s['positives_detected']}/{calib['n_positives']}" if s["vclass"] == "snv" else ""
        print(f"  {s['metric']:16s} {s['vclass']:5s} background>{s['background_thr']:.3g} (n={s['negatives_scored']})"
              f"  strong>={s['strong_thr'] if s['strong_thr'] is None else round(s['strong_thr'], 4)}{det}")

    print("[5/6] Score leftovers")
    scored = scoring.score_table(scorer, leftovers)

    print("[6/6] Merge and report")
    gene_table, scored = report.merge(phenotypes, scored, calib)
    gene_table.to_csv(out / "gene_summary.tsv", sep="\t", index=False)
    scored.to_csv(out / "scored_leftovers.tsv", sep="\t", index=False)
    stats = dict(absent_to_ref=a.absent_to_ref, n_region=len(variants), n_known=int(variants.pharmcat_known.sum()), n_rare=len(leftovers))
    sample = a.sample or Path(a.vcf).name.split(".")[0]
    rel_html = os.path.relpath(pharmcat_html, out) if pharmcat_html else "#"
    report.write_html(out / "report.html", sample, gene_table, scored, calib, pos, neg, rel_html, stats)
    (out / "run_stats.json").write_text(json.dumps(stats | {"tiers": gene_table.tier.value_counts().to_dict()}, indent=1))
    print(f"Done -> {out / 'report.html'}")
    print(gene_table[gene_table.scored_panel][["gene", "diplotype", "phenotype", "n_leftover", "n_weak", "n_strong", "tier"]].to_string(index=False))


if __name__ == "__main__":
    main()
