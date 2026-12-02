# PharmCAT + AlphaGenome

PharmCAT gives the clinical baseline (star alleles, phenotypes, CPIC/DPWG guidance).
AlphaGenome adds a **research layer** for the rare variants PharmCAT ignores: non-coding and
splicing changes in and around pharmacogenes. AlphaGenome results never change a PharmCAT
phenotype; they become review flags.

```
VCF ─► PharmCAT (Docker) ───────────────────────────────► phenotypes ─┐
  └──► variants in gene ± 50 kb ─► drop PharmCAT positions             ├─► tiered report
         ─► VEP/gnomAD AF ─► rare (<1% or novel) ─► AlphaGenome ──────┘
                         calibration: known splice/promoter star alleles vs common background
```

## Setup

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
docker pull pgkb/pharmcat:3.4.0
echo "ALPHAGENOME_API_KEY=..." > .env    # git-ignored
```

## Run

```bash
.venv/bin/python run_pipeline.py data/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz --sample HG001 --absent-to-ref
```

| Option | Use |
|---|---|
| `--absent-to-ref` | Treat PGx sites missing from the VCF as 0/0. Only for variant-only VCFs (like GIAB benchmarks); prefer a gVCF / all-sites VCF. Genes on chromosomes with no records (e.g. G6PD on chrX here) are reported as not assessable. |
| `--outside-calls FILE` | PharmCAT outside-call TSV, e.g. a CYP2D6 diplotype from Cyrius/Aldy/StellarPGx. |
| `--cyp2d6-research` | PharmCAT's research-mode CYP2D6 call from VCF (no SV detection). |
| `--max-variants N` | Cap AlphaGenome calls for a quick trial. |
| `--skip-pharmcat` | Reuse the PharmCAT output already in `--out`. |

AlphaGenome scores are cached per variant in `data/cache/alphagenome/`, so re-runs and
threshold changes cost no API calls.

## Outputs (`results/`)

- `report.html`: combined report (clinical PharmCAT table first, research section clearly labelled)
- `pharmcat/HG001.report.html`: PharmCAT's own report with prescribing recommendations
- `gene_summary.tsv`: per gene phenotype, leftover/flag counts, tier
- `scored_leftovers.tsv`: every rare leftover with AlphaGenome metrics and flags
- `calibration.json`, `calibration_positives.tsv`, `calibration_negatives.tsv`

## How flags and tiers work

Per variant, scores are restricted to the target gene in tissues where it matters
(`pgx/config.py`, e.g. liver/small intestine for CYPs, skeletal muscle for RYR1):

- `expr_lfc`: predicted RNA log-fold-change (signed)
- `splice_site`, `splice_usage`, `splice_junction`: predicted splicing disruption

Two calibrated levels per metric (`pgx/calibrate.py`):

- **Background**: the maximum across common (AF ≥ 5%) non-coding variants from the same genes,
  computed **separately for SNVs and indels**. AlphaGenome predicts much larger effects for
  indels (in NA12878 the indel expression background is ~40× the SNV one), so a shared background
  over-flags indels. Above background = **weak** flag.
- **Strong**: the weakest known regulatory/splicing star allele (CYP3A5\*3, CYP2D6\*4/\*41,
  CYP2C19\*2/\*17) that clears the background. A metric may raise strong flags only if this is
  ≥ 2× its background. Splice metrics pass easily (~7–20×). Predicted expression change does
  not: the true controls (e.g. CYP2C19\*17 at |LFC| ≈ 0.02) sit right at the noise level, so
  expression flags stay weak.

Splice flags count as loss of function; expression flags take the LFC sign.

| Tier | Meaning |
|---|---|
| 0 | No flag: report PharmCAT as-is |
| 1 | Weak signal only: above background, below any known functional allele. Note only. |
| 2 | Strong flag in the same direction as the PharmCAT phenotype |
| 3 | Strong flag conflicting with, or not comparable to, the phenotype: expert review / TDM |

## Limitations

- Predicted signal changes are not enzyme activity; there's no validated score→phenotype mapping.
- Variants are scored singly on the reference background, not on the patient's haplotype.
- No structural variants (CYP2D6 deletions/duplications/hybrids): use Cyrius/Aldy or long reads.
- Rare coding variants are listed separately; AlphaMissense is the better tool for them.
- Scoring sends variant coordinates to Google's AlphaGenome API (non-commercial terms).
  Check consent and data governance before using patient data.


## Data and models

Data, models, credentials, and any patient or clinical records are not included in this repository.
