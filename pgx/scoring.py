"""AlphaGenome variant scoring, reduced to a few per-gene, tissue-relevant metrics.

Each variant is scored once over a 1 Mb window; raw tidy scores are cached on disk so
re-runs (and threshold changes) never hit the API again.
"""
import hashlib
import os

import numpy as np
import pandas as pd
from dotenv import load_dotenv

from . import config

METRICS = ["expr_lfc", "expr_quantile", "splice_site", "splice_usage", "splice_junction"]


class Scorer:
    def __init__(self):
        from alphagenome.models import dna_client, variant_scorers
        load_dotenv(config.ROOT / ".env")
        key = os.environ.get("ALPHAGENOME_API_KEY")
        if not key:
            raise SystemExit("ALPHAGENOME_API_KEY missing (set it in .env)")
        self._dna_client = dna_client
        self._vs = variant_scorers
        self.model = dna_client.create(key)
        self.scorers = [variant_scorers.RECOMMENDED_VARIANT_SCORERS[k] for k in config.SCORER_KEYS]
        self.cache_dir = config.CACHE / "alphagenome"
        self.cache_dir.mkdir(parents=True, exist_ok=True)

    def raw(self, chrom, pos, ref, alt):
        """Tidy AlphaGenome scores for one variant (all genes, all tracks)."""
        key = hashlib.sha1(f"{chrom}:{pos}:{ref}>{alt}".encode()).hexdigest()[:16]
        path = self.cache_dir / f"{key}.parquet"
        if path.exists():
            return pd.read_parquet(path)
        from alphagenome.data import genome
        v = genome.Variant(chromosome=chrom, position=int(pos), reference_bases=ref, alternate_bases=alt)
        interval = v.reference_interval.resize(self._dna_client.SEQUENCE_LENGTH_1MB)
        scores = self.model.score_variant(interval=interval, variant=v, variant_scorers=self.scorers)
        df = self._vs.tidy_scores([scores])
        keep = ["gene_name", "output_type", "track_name", "ontology_curie", "biosample_name",
                "junction_Start", "junction_End", "raw_score", "quantile_score"]
        df = df[[c for c in keep if c in df.columns]].copy()
        for c in ("gene_name", "output_type", "track_name", "ontology_curie", "biosample_name"):
            df[c] = df[c].astype("string")
        df.to_parquet(path)
        return df


def summarise(raw, gene, tissues):
    """Collapse raw tracks to the target gene in its relevant tissues.

    expr_lfc        signed predicted log-fold-change in RNA of the gene (largest |effect|)
    expr_quantile   matching quantile score (-1..1, vs. common-variant background)
    splice_*        max raw splice disruption (sites are tissue-agnostic)
    """
    g = raw[raw.gene_name == gene]
    tissue_mask = g.ontology_curie.isin(tissues)
    out = dict.fromkeys(METRICS, np.nan)
    out["tissues_scored"] = ""

    rna = g[(g.output_type == "RNA_SEQ") & tissue_mask]
    if len(rna):
        top = rna.loc[rna.raw_score.abs().idxmax()]
        out.update(expr_lfc=top.raw_score, expr_quantile=top.quantile_score)
        out["tissues_scored"] = ", ".join(sorted(rna.biosample_name.dropna().unique()))

    def mx(kind, tissue_specific=True):
        s = g[g.output_type == kind]
        if tissue_specific:
            s = s[s.ontology_curie.isin(tissues)]
        return s.raw_score.abs().max() if len(s) else np.nan

    out["splice_site"] = mx("SPLICE_SITES", tissue_specific=False)
    out["splice_usage"] = mx("SPLICE_SITE_USAGE")
    out["splice_junction"] = mx("SPLICE_JUNCTIONS")
    return out


def score_table(scorer, variants):
    """variants: DataFrame with gene, chrom, pos, ref, alt. Returns it with metric columns."""
    rows = []
    for i, r in enumerate(variants.itertuples(index=False), 1):
        try:
            raw = scorer.raw(r.chrom, r.pos, r.ref, r.alt)
            s = summarise(raw, r.gene, config.GENES[r.gene])
            s["score_error"] = ""
        except Exception as e:  # keep the pipeline going; surface the failure in the report
            s = dict.fromkeys(METRICS, np.nan) | {"tissues_scored": "", "score_error": str(e)[:200]}
        rows.append(s)
        if i % 10 == 0 or i == len(variants):
            print(f"  AlphaGenome scored {i}/{len(variants)}")
    return pd.concat([variants.reset_index(drop=True), pd.DataFrame(rows)], axis=1)
