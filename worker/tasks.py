import time

import crispr_engine  # pybind11 module compiled from engine/
from celery.exceptions import SoftTimeLimitExceeded
from celery.utils.log import get_task_logger

from celery_app import app

log = get_task_logger(__name__)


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

    return {
        "query": query,
        "max_mismatch": max_mismatch,
        "assembly": "GRCh38",
        "coordinate_system": "0-based, half-open",
        "n_hits": len(hits),
        "hits_by_mismatch": by_mm,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "hits": hits,  # {chrom,start,end,strand,mismatches,target,pam}
    }
