"""Derive flag thresholds from known-functional star alleles vs. common background variants.

Two levels per metric:

  background  the maximum (NEG_PERCENTILE) of the metric among common, non-coding variants
              of the same class (SNV or indel) from the same gene panel. Above it = "weak"
              flag: unusual, but not necessarily functional. Indels get their own background
              because AlphaGenome predicts systematically larger effects for them.
  strong      the weakest positive control that clears the background, i.e. an effect at
              least as large as a known clinically functional star allele. A metric may only
              raise strong flags if this is >= MIN_SEPARATION x its SNV background; otherwise
              the controls are indistinguishable from noise and the metric stays weak-only.

AlphaGenome's absolute effect sizes are small (CYP2C19*17, a real promoter gain allele, has
|LFC| ~0.02), so fixed cut-offs are a poor substitute for this empirical calibration.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from . import config, scoring

NEG_PERCENTILE = 100
N_NEGATIVES = 40          # per variant class
COMMON_AF = 0.05
# Floors only guard against a degenerate (all ~0) background; they should never bind.
FLOORS = {"expr_lfc": 0.002, "splice_site": 0.005, "splice_usage": 0.005, "splice_junction": 0.02}
FLAG_METRICS = ["expr_lfc", "splice_site", "splice_usage", "splice_junction"]
CLASSES = ("snv", "indel")
MIN_SEPARATION = 2.0


def variant_class(ref, alt):
    return "snv" if len(ref) == 1 and len(alt) == 1 else "indel"


def pick_negatives(annotated, vclass, n=N_NEGATIVES, seed=7):
    """Common, PharmCAT-undefined, non-coding variants of one class, spread across genes."""
    pool = annotated[(~annotated.pharmcat_known) & (annotated.gnomad_af >= COMMON_AF)
                     & (annotated.gnomad_af <= 1 - COMMON_AF)
                     & (~annotated.consequence.isin(["missense_variant", "stop_gained", "frameshift_variant"]))]
    pool = pool[[variant_class(r, a) == vclass for r, a in zip(pool.ref, pool.alt)]]
    pool = pool.drop_duplicates("variant_id")
    per_gene = max(1, n // max(1, pool.gene.nunique()))
    shuffled = pool.sample(frac=1, random_state=seed)
    picks = shuffled[shuffled.groupby("gene").cumcount() < per_gene]
    if len(picks) < n:
        rest = pool.drop(picks.index)
        picks = pd.concat([picks, rest.sample(min(len(rest), n - len(picks)), random_state=seed)])
    return picks.head(n).assign(vclass=vclass)


def run(scorer, annotated, out_dir=config.RESULTS):
    pos = pd.DataFrame(config.POSITIVE_CONTROLS)
    pos_scored = scoring.score_table(scorer, pos)
    cols = ["gene", "chrom", "pos", "ref", "alt", "variant_id", "gnomad_af", "consequence", "vclass"]
    neg = pd.concat([pick_negatives(annotated, c) for c in CLASSES])[cols]
    neg_scored = scoring.score_table(scorer, neg)
    failed = (neg_scored.score_error != "").sum() + (pos_scored.score_error != "").sum()
    if failed:
        print(f"  WARNING: {failed} calibration variants failed to score; see results/calibration_*.tsv")
    return derive(pos_scored, neg_scored, out_dir)


def derive(pos_scored, neg_scored, out_dir, percentile=NEG_PERCENTILE):
    """Thresholds from already-scored positive controls and background variants."""
    background, strong, separation = {c: {} for c in CLASSES}, {}, []
    for m in FLAG_METRICS:
        for c in CLASSES:
            bg = neg_scored.loc[neg_scored.vclass == c, m].abs().dropna()
            background[c][m] = float(max(np.percentile(bg, percentile) if len(bg) else np.inf, FLOORS[m]))
        # positives are all SNVs, so they are judged against the SNV background
        pv = pos_scored[m].abs()
        hits = pv > background["snv"][m]
        strong[m] = float(max(pv[hits].min(), background["snv"][m])) if hits.any() else np.inf
        trusted = strong[m] >= MIN_SEPARATION * background["snv"][m]
        if not trusted:
            strong[m] = np.inf
        for c in CLASSES:
            bg = neg_scored.loc[neg_scored.vclass == c, m].abs().dropna()
            separation.append(dict(metric=m, vclass=c, background_thr=background[c][m],
                                   strong_thr=strong[m] if trusted else None,
                                   can_flag_strong="yes" if trusted else "no (controls ~ background)",
                                   negatives_scored=int(len(bg)),
                                   positives_detected=int(hits.sum()) if c == "snv" else None,
                                   detected=", ".join(pos_scored.loc[hits, "name"]) if c == "snv" else ""))

    calib = dict(background=background, strong=strong, separation=separation, min_separation=MIN_SEPARATION,
                 neg_percentile=percentile, n_negatives=int(len(neg_scored)),
                 n_positives=int(len(pos_scored)))
    pos_scored["vclass"] = "snv"
    for df in (pos_scored, neg_scored):
        annotate_flags(df, calib)
    out_dir.mkdir(parents=True, exist_ok=True)
    finite = lambda x: None if isinstance(x, float) and not np.isfinite(x) else x
    (out_dir / "calibration.json").write_text(json.dumps(
        calib | dict(strong={m: finite(v) for m, v in strong.items()}), indent=2))
    pos_scored.to_csv(out_dir / "calibration_positives.tsv", sep="\t", index=False)
    neg_scored.to_csv(out_dir / "calibration_negatives.tsv", sep="\t", index=False)
    return calib, pos_scored, neg_scored


def _hits(row, thresholds):
    return [m for m in FLAG_METRICS if pd.notna(row[m]) and abs(row[m]) > thresholds[m]]


def annotate_flags(df, calib):
    """Add flagged_by / flag_strength / predicted_direction columns in place."""
    flagged_by, strength, direction = [], [], []
    for _, r in df.iterrows():
        vc = r.get("vclass") or variant_class(r.ref, r.alt)
        weak = _hits(r, calib["background"][vc])
        strong = [m for m in weak if abs(r[m]) >= calib["strong"][m]]
        flagged_by.append(", ".join(f"{m}{'*' if m in strong else ''}" for m in weak))
        strength.append("strong" if strong else "weak" if weak else "")
        if not weak:
            direction.append("")
        elif any(m.startswith("splice") for m in (strong or weak)):
            direction.append("loss")       # splice disruption -> loss of function
        else:
            direction.append("gain" if r["expr_lfc"] > 0 else "loss")
    df["flagged_by"], df["flag_strength"], df["predicted_direction"] = flagged_by, strength, direction
    return df


def pool(cal_dirs, out_dir, percentile=95):
    """Recalibrate on the union of several runs' background variants (no new API calls).

    A max over ~10 splice-scored background variants is fragile: one common variant with a
    large predicted effect (e.g. rs3735451 in CYP3A4) can disable a metric. Pooling and
    using a high percentile is more robust.
    """
    negs = [pd.read_csv(Path(d) / "calibration_negatives.tsv", sep="\t") for d in cal_dirs]
    neg = pd.concat(negs).drop_duplicates("variant_id")
    pos = pd.read_csv(Path(cal_dirs[0]) / "calibration_positives.tsv", sep="\t")
    keep = [c for c in neg.columns if c not in ("flagged_by", "flag_strength", "predicted_direction")]
    pos = pos[[c for c in pos.columns if c not in ("flagged_by", "flag_strength", "predicted_direction")]]
    return derive(pos, neg[keep], Path(out_dir), percentile)


def load(cal_dir):
    """Reuse a previous calibration (e.g. one cohort-wide calibration for many samples)."""
    cal_dir = Path(cal_dir)
    calib = json.loads((cal_dir / "calibration.json").read_text())
    calib["strong"] = {m: np.inf if v is None else v for m, v in calib["strong"].items()}
    pos = pd.read_csv(cal_dir / "calibration_positives.tsv", sep="\t")
    neg = pd.read_csv(cal_dir / "calibration_negatives.tsv", sep="\t")
    return calib, pos, neg
