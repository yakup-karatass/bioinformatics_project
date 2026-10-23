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


settings = Settings()
