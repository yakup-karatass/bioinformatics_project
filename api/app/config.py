import os
from dataclasses import dataclass


@dataclass(frozen=True)
class Settings:
    redis_url: str = os.getenv("REDIS_URL", "redis://redis:6379/2")  # app state (dedup, rate limit)
    broker_url: str = os.getenv("CELERY_BROKER_URL", "redis://redis:6379/0")
    result_backend: str = os.getenv("CELERY_RESULT_BACKEND", "redis://redis:6379/1")
    task_name: str = "crispr.search_offtargets"
    queue: str = "search"
    job_ttl_s: int = 24 * 3600
    assembly: str = os.getenv("CRISPR_ASSEMBLY", "GRCh38")
    index_id: str = os.getenv("CRISPR_INDEX_ID", "default")
    scoring_version: int = int(os.getenv("CRISPR_SCORING_VERSION", "3"))
    sse_max_duration_s: int = int(os.getenv("SSE_MAX_DURATION_S", "900"))
    sse_heartbeat_s: float = float(os.getenv("SSE_HEARTBEAT_S", "15"))


settings = Settings()
