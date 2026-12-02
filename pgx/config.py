"""Static configuration: gene panel, tissues, calibration controls."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
CACHE = DATA / "cache"

PHARMCAT_IMAGE = "pgkb/pharmcat:3.4.0"

# Tissues where each gene's expression matters for drug response (UBERON / CL curies
# as they appear in AlphaGenome track metadata).
LIVER = ["UBERON:0002107", "UBERON:0001114", "UBERON:0001115", "CL:0000182"]
INTESTINE = ["UBERON:0002108"]
MUSCLE = ["UBERON:0001134", "UBERON:0008450"]
LUNG = ["UBERON:0002048"]
BLOOD = ["UBERON:0013756", "CL:2000001"]
KIDNEY = ["UBERON:0002113"]

# PharmCAT-called genes (CYP2D6 needs an outside caller and is scored here for research only;
# genes on chromosomes absent from the input VCF, e.g. G6PD for chr1-22-only files, are skipped).
GENES = {
    "ABCG2": LIVER + INTESTINE + KIDNEY,
    "CACNA1S": MUSCLE,
    "CFTR": LUNG + INTESTINE,
    "CYP2B6": LIVER,
    "CYP2C19": LIVER + INTESTINE,
    "CYP2C9": LIVER + INTESTINE,
    "CYP2D6": LIVER + INTESTINE,
    "CYP3A4": LIVER + INTESTINE,
    "CYP3A5": LIVER + INTESTINE,
    "CYP4F2": LIVER,
    "DPYD": LIVER + BLOOD,
    "G6PD": BLOOD,
    "IFNL3": LIVER + BLOOD,
    "NAT2": LIVER + INTESTINE,
    "NUDT15": BLOOD + LIVER,
    "RYR1": MUSCLE,
    "SLCO1B1": LIVER,
    "TPMT": BLOOD + LIVER,
    "UGT1A1": LIVER + INTESTINE,
    "VKORC1": LIVER,
}

FLANK_BP = 50_000          # regulatory window either side of the gene body
RARE_AF = 0.01             # gnomAD genomes allele frequency cut-off
SCORER_KEYS = ("RNA_SEQ", "SPLICE_SITES", "SPLICE_SITE_USAGE", "SPLICE_JUNCTIONS")

# Known regulatory / splicing star alleles (GRCh38, + strand). Ref bases verified
# against Ensembl. expected: direction of the true functional effect.
POSITIVE_CONTROLS = [
    dict(name="CYP3A5*3", rsid="rs776746", gene="CYP3A5", chrom="chr7", pos=99672916, ref="T", alt="C", expected="loss", mechanism="cryptic splice site"),
    dict(name="CYP2D6*41", rsid="rs28371725", gene="CYP2D6", chrom="chr22", pos=42127803, ref="C", alt="T", expected="loss", mechanism="splicing defect"),
    dict(name="CYP2D6*4", rsid="rs3892097", gene="CYP2D6", chrom="chr22", pos=42128945, ref="C", alt="T", expected="loss", mechanism="splice acceptor"),
    dict(name="CYP2C19*2", rsid="rs4244285", gene="CYP2C19", chrom="chr10", pos=94781859, ref="G", alt="A", expected="loss", mechanism="cryptic splice site"),
    dict(name="CYP2C19*17", rsid="rs12248560", gene="CYP2C19", chrom="chr10", pos=94761900, ref="C", alt="T", expected="gain", mechanism="promoter, increased transcription"),
]
