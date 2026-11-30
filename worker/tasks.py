import os
import time

import crispr_engine  # pybind11 module compiled from engine/
from celery.exceptions import SoftTimeLimitExceeded
from celery.utils.log import get_task_logger

import model_runtime
from celery_app import app
from scoring import (
    CFD_TABLE_VERSION,
    alignment_string,
    cfd_score,
    guide_specificity,
    mit_score,
)

log = get_task_logger(__name__)

# Bump whenever the scoring output changes shape or values, so cached results
# from an older build are distinguishable from current ones.
SCORING_VERSION = int(os.getenv("CRISPR_SCORING_VERSION", "3"))


def _searched_contigs() -> list[str] | None:
    """Contigs the mounted index covers, as declared by the operator.

    Returns None when nothing is declared, which the interface shows as an
    unknown scope rather than guessing.  Names are normalised to Ensembl's
    style (22, not chr22) to match the contig names in hits.
    """
    raw = os.getenv("CRISPR_INDEX_CONTIGS", "").strip()
    if not raw:
        return None
    contigs: list[str] = []
    for part in raw.split(","):
        name = part.strip()
        if not name:
            continue
        bare = name[3:] if name.lower().startswith("chr") else name
        if bare not in contigs:
            contigs.append(bare)
    return contigs or None


@app.task(
    bind=True,
    name="crispr.search_offtargets",
    soft_time_limit=900,
    time_limit=960,
    autoretry_for=(MemoryError, OSError),
    retry_backoff=True,
    max_retries=2,
)
def search_offtargets_task(self, query: str, max_mismatch: int = 3) -> dict:
    """Run the FM-index scan; returns JSON-serialisable genomic coordinates."""
    t0 = time.perf_counter()
    try:
        hits = crispr_engine.search_offtargets(query, max_mismatch)
    except ValueError:  # pybind11 maps std::invalid_argument -> ValueError; not retryable
        raise
    except SoftTimeLimitExceeded:
        log.error("search timed out for %s", query)
        raise

    by_mm = {i: 0 for i in range(max_mismatch + 1)}
    for h in hits:
        by_mm[h["mismatches"]] += 1
        h["mit_score"] = mit_score(query, h["target"])
        h["cfd_score"] = cfd_score(query, h["target"], h["pam"])
        h["alignment"] = alignment_string(query, h["target"])

    # One batched call for the whole hit list rather than one per site.
    models = ["MIT (Hsu et al. 2013)", "CFD (Doench et al. 2016)"]
    if hits:
        scores, attention = model_runtime.score_pairs(
            [query] * len(hits), [h["target"] for h in hits])
        model_available = scores is not None
    else:
        # Empty scans still report whether the model loaded successfully.
        model_available = model_runtime.available()
        scores, attention = ([], []) if model_available else (None, None)
    if scores is not None:
        models.append("CNN-BiLSTM+attention (this project)")
        for hit, score, weights in zip(hits, scores, attention):
            hit["model_score"] = round(float(score), 6)
            hit["attention"] = [round(float(w), 5) for w in weights]

    return {
        "query": query,
        "max_mismatch": max_mismatch,
        # The same engine can search a toy FASTA, chr22, or a full GRCh38
        # index.  Deployment selects the truthful label without coupling it
        # to a filename.
        "assembly": os.getenv("CRISPR_ASSEMBLY", "GRCh38"),
        # The assembly names the reference; these name the part of it that was
        # actually searched.  A guide can only be called clean where the index
        # looked.
        "index_id": os.getenv("CRISPR_INDEX_ID", "default"),
        "searched_contigs": _searched_contigs(),
        "coordinate_system": "0-based, half-open",
        "n_hits": len(hits),
        "hits_by_mismatch": by_mm,
        "scoring": {
            "models": models,
            "scoring_version": SCORING_VERSION,
            "cfd_table_version": CFD_TABLE_VERSION,
            "model_available": model_available,
            "mit_guide_specificity": guide_specificity(hits),
            "note": (
                "MIT scores are on a 0-100 relative activity scale; CFD and the "
                "model are on 0-1. For all three, higher means higher predicted "
                "off-target activity. This search accepts only NGG PAMs, so the "
                "CFD PAM term is always 1.0."
            ),
        },
        "elapsed_s": round(time.perf_counter() - t0, 3),
        # {chrom,start,end,strand,mismatches,target,pam,
        #  mit_score,cfd_score,alignment,model_score,attention}
        "hits": hits,
    }
