"""Merge PharmCAT phenotypes with AlphaGenome flags, assign review tiers, write the report."""
import html
import json
from datetime import date

import pandas as pd

from . import calibrate, config

TIERS = {
    0: ("No flag", "No rare leftover variant exceeded the background. Report PharmCAT as-is."),
    1: ("Weak signal", "Predicted effect above the common-variant background but smaller than any known "
                       "functional star allele. Note only."),
    2: ("Concordant", "Effect comparable to a known functional allele, in the same direction as the PharmCAT "
                      "phenotype; function may be further from normal than the genotype suggests."),
    3: ("Needs expert review", "Effect comparable to a known functional allele that conflicts with, or cannot be "
                               "compared to, the PharmCAT phenotype; consider expert review / drug monitoring."),
}


def tier_for(function, strong_dirs, any_weak):
    if strong_dirs:
        concordant = function in ("reduced", "increased") and all(
            (d == "loss" and function == "reduced") or (d == "gain" and function == "increased")
            for d in strong_dirs)
        return 2 if concordant else 3
    return 1 if any_weak else 0


def merge(phenotypes, scored, calib):
    scored = calibrate.annotate_flags(scored.copy(), calib)
    genes = []
    for sym in sorted(set(config.GENES) | set(phenotypes)):
        p = phenotypes.get(sym, dict(gene=sym, diplotype="not reported", phenotype="n/a",
                                     activity_score="", call_source="", uncalled_haplotypes=0, function="unknown"))
        v = scored[scored.gene == sym]
        flagged = v[v.predicted_direction != ""]
        strong = flagged[flagged.flag_strength == "strong"]
        dirs = sorted(set(strong.predicted_direction))
        t = tier_for(p["function"], dirs, len(flagged) > 0)
        genes.append(p | dict(n_leftover=len(v), n_weak=len(flagged) - len(strong), n_strong=len(strong),
                              n_coding=int(v.coding.sum()) if len(v) else 0,
                              flag_directions=", ".join(dirs), tier=t, scored_panel=sym in config.GENES))
    return pd.DataFrame(genes), scored


# ---------------------------------------------------------------- HTML rendering
CSS = """
:root{--bg:#fff;--fg:#1b1f24;--muted:#5b6470;--line:#d9dee4;--card:#f6f8fa;
--t0:#e8f3ec;--t0f:#1d6b3a;--t1:#eef1f4;--t1f:#4a5563;--t2:#fff4dc;--t2f:#8a5a00;--t3:#fde7e7;--t3f:#a12020;--accent:#2457c5}
@media (prefers-color-scheme:dark){:root{--bg:#0f1216;--fg:#e6e9ee;--muted:#9aa4b1;--line:#2b323b;
--card:#171b21;--t0:#13281b;--t0f:#7fd39d;--t1:#20262e;--t1f:#b4bfcc;--t2:#2c2410;--t2f:#f2c55c;--t3:#331517;--t3f:#ff8f8f;--accent:#7aa2ff}}
body{background:var(--bg);color:var(--fg);font:15px/1.5 -apple-system,system-ui,sans-serif;margin:0}
main{max-width:1180px;margin:0 auto;padding:24px 16px 64px}
h1{font-size:26px;margin:0 0 4px}h2{margin-top:40px;border-bottom:1px solid var(--line);padding-bottom:6px}
.muted{color:var(--muted)}.banner{border:1px solid var(--line);background:var(--card);border-radius:8px;padding:12px 16px}
.research{border-left:4px solid var(--t2f)}
.wrap{overflow-x:auto}table{border-collapse:collapse;width:100%;font-size:13.5px;margin:10px 0}
th,td{text-align:left;padding:6px 8px;border-bottom:1px solid var(--line);vertical-align:top;white-space:nowrap}
th{font-weight:600;color:var(--muted)}td.num{text-align:right;font-variant-numeric:tabular-nums}
.pill{display:inline-block;padding:1px 8px;border-radius:999px;font-size:12px;font-weight:600}
.t0{background:var(--t0);color:var(--t0f)}.t1{background:var(--t1);color:var(--t1f)}.t2{background:var(--t2);color:var(--t2f)}.t3{background:var(--t3);color:var(--t3f)}
code{font-size:12.5px}details{margin:10px 0}summary{cursor:pointer;color:var(--accent)}
ul{padding-left:20px}
"""


def _table(df, cols, num=()):
    h = "".join(f"<th>{html.escape(label)}</th>" for _, label in cols)
    body = []
    for _, r in df.iterrows():
        cells = []
        for c, _ in cols:
            v = r.get(c, "")
            if c in num and pd.notna(v) and v != "":
                cells.append(f'<td class="num">{v:.3g}</td>')
            elif c == "tier":
                cells.append(f'<td><span class="pill t{v}">Tier {v} · {TIERS[v][0]}</span></td>')
            else:
                cells.append(f"<td>{html.escape('' if pd.isna(v) else str(v))}</td>")
        body.append("<tr>" + "".join(cells) + "</tr>")
    return f'<div class="wrap"><table><thead><tr>{h}</tr></thead><tbody>{"".join(body)}</tbody></table></div>'


VAR_COLS = [("gene", "Gene"), ("variant_id", "Variant"), ("vep_rsid", "rsID"), ("zygosity", "Zyg."),
            ("consequence", "Consequence"), ("gnomad_af", "gnomAD AF"), ("expr_lfc", "Expr. LFC"),
            ("expr_quantile", "Expr. quantile"), ("splice_site", "Splice site"),
            ("splice_usage", "Splice usage"), ("splice_junction", "Splice junction"),
            ("flagged_by", "Flagged by"), ("flag_strength", "Strength"), ("predicted_direction", "Direction")]
NUMS = ("gnomad_af", "expr_lfc", "expr_quantile", "splice_site", "splice_usage", "splice_junction")


def write_html(path, sample, genes, scored, calib, pos, neg, pharmcat_html, stats):
    sep_rows = pd.DataFrame(calib["separation"])
    sep_rows["positives_detected"] = sep_rows.positives_detected.map(lambda x: "" if pd.isna(x) else f"{int(x)}/{calib['n_positives']}")
    sep_rows = sep_rows.fillna("")
    flagged = scored[scored.flag_strength == "strong"].sort_values(["gene", "pos"])
    weak = scored[scored.flag_strength == "weak"].sort_values(["gene", "pos"])
    coding = scored[scored.coding]
    clinical = genes[["gene", "diplotype", "phenotype", "activity_score", "call_source", "uncalled_haplotypes"]]

    tier_list = "".join(f'<li><span class="pill t{k}">Tier {k} · {n}</span> {html.escape(d)}</li>'
                        for k, (n, d) in TIERS.items())
    doc = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>PGx + AlphaGenome Report</title>
<style>{CSS}</style></head><body><main>
<h1>Pharmacogenomics report: {html.escape(sample)}</h1>
<p class="muted">Generated {date.today().isoformat()} · GRCh38 · PharmCAT {config.PHARMCAT_IMAGE.split(':')[1]} ·
AlphaGenome (1&nbsp;Mb context) · Research use only, not for clinical decisions.</p>

<h2>1 · Clinical baseline (PharmCAT)</h2>
<p>Star-allele diplotypes and phenotypes as called by PharmCAT. These are the only results that map to
CPIC/DPWG guidance. Full prescribing recommendations are in the
<a href="{html.escape(pharmcat_html)}">PharmCAT HTML report</a>.</p>
{_table(clinical, [("gene","Gene"),("diplotype","Diplotype"),("phenotype","Phenotype"),
                   ("activity_score","Activity score"),("call_source","Call source"),("uncalled_haplotypes","Uncalled haplotypes")])}
<p class="muted">CYP2D6 is not called from VCF by PharmCAT; supply an outside call (Cyrius / Aldy / StellarPGx)
via <code>--outside-calls</code>. Genes on chromosomes with no records in the input VCF are shown as not assessable.
{"Sites absent from the VCF were treated as reference (<code>--absent-to-ref</code>)." if stats.get("absent_to_ref") else ""}</p>

<h2>2 · Research layer: variants PharmCAT does not interpret</h2>
<div class="banner research"><b>Variants of uncertain significance.</b> AlphaGenome predicts changes in RNA
expression and splicing for rare variants that are absent from PharmCAT allele definitions. Predictions are
not measured function and do not change the phenotype above. Treat them as hypotheses for review.</div>
<ul>{tier_list}</ul>
{_table(genes[genes.scored_panel], [("gene","Gene"),("phenotype","PharmCAT phenotype"),("function","Function class"),
                ("n_leftover","Rare leftovers"),("n_strong","Strong flags"),("n_weak","Weak flags"),
                ("flag_directions","Strong-flag direction"),
                ("tier","Tier")])}

<h3>Strong flags (effect comparable to a known functional allele)</h3>
{_table(flagged, VAR_COLS, NUMS) if len(flagged) else '<p class="muted">None.</p>'}
<details><summary>{len(weak)} weak flags (above background only)</summary>
{_table(weak, VAR_COLS, NUMS) if len(weak) else '<p class="muted">None.</p>'}</details>
<p class="muted">In “Flagged by”, * marks metrics at strong level.</p>

<h3>Rare coding variants (better assessed with AlphaMissense)</h3>
{_table(coding, VAR_COLS, NUMS) if len(coding) else '<p class="muted">None.</p>'}

<details><summary>All {len(scored)} scored rare leftover variants</summary>
{_table(scored.sort_values(["gene","pos"]), VAR_COLS + [("score_error","Error")], NUMS)}</details>

<h2>3 · Calibration</h2>
<p>Two levels per metric. <b>Background</b>: the {"maximum" if calib['neg_percentile']==100 else str(calib['neg_percentile'])+"th percentile"}
across common (gnomAD AF ≥ 5%), non-coding variants from the same genes, computed separately for SNVs and indels
({calib['n_negatives']} background variants in total). Indels get their own background because AlphaGenome predicts
systematically larger effects for them. <b>Strong</b>: the weakest of the {calib['n_positives']} known regulatory/splicing
star alleles that clears the background, used only when it is at least {calib['min_separation']:g}× the SNV background
(otherwise the metric cannot tell controls from noise and can raise weak flags only). Splice metrics are only produced near splice sites, so fewer background
variants contribute to them.</p>
{_table(sep_rows, [("metric","Metric"),("vclass","Class"),("background_thr","Background thr."),("strong_thr","Strong thr."),
                   ("can_flag_strong","Strong flags allowed"),("negatives_scored","Background n"),("positives_detected","Positives detected"),("detected","Controls detected")],
        ("background_thr","strong_thr"))}
<h3>Positive controls</h3>
{_table(pos, [("name","Allele"),("rsid","rsID"),("mechanism","Mechanism"),("expected","Expected"),
              ("expr_lfc","Expr. LFC"),("expr_quantile","Expr. quantile"),("splice_site","Splice site"),
              ("splice_usage","Splice usage"),("splice_junction","Splice junction"),
              ("flagged_by","Flagged by"),("flag_strength","Strength"),("predicted_direction","Predicted")], NUMS)}
<details><summary>Background (negative) variants</summary>
{_table(neg, [("gene","Gene"),("vclass","Class"),("variant_id","Variant"),("gnomad_af","gnomAD AF"),("consequence","Consequence"),
              ("expr_lfc","Expr. LFC"),("splice_site","Splice site"),("splice_usage","Splice usage"),
              ("splice_junction","Splice junction"),("flagged_by","Flagged by")], NUMS)}</details>

<h2>4 · Pipeline summary and limitations</h2>
<ul>
<li>{stats['n_region']} non-reference calls in {len(config.GENES)} genes ± {config.FLANK_BP//1000} kb;
{stats['n_known']} at PharmCAT-defined positions; {stats['n_rare']} rare (gnomAD genomes AF &lt; {config.RARE_AF:.0%}
or absent) leftovers scored.</li>
<li>Each variant is scored alone on the reference background, not on the patient's haplotype.</li>
<li>No validated mapping exists from AlphaGenome scores to CPIC activity scores or phenotypes.</li>
<li>Structural variants (CYP2D6 deletions/duplications/hybrids) are not assessed.</li>
<li>Scoring sends variant coordinates to Google's AlphaGenome API (non-commercial terms). Check consent and
data governance before using patient data.</li>
</ul>
</main></body></html>"""
    path.write_text(doc)
