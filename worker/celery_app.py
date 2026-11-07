import os

from celery import Celery
from celery.signals import worker_ready

BROKER = os.getenv("CELERY_BROKER_URL", "redis://redis:6379/0")
BACKEND = os.getenv("CELERY_RESULT_BACKEND", "redis://redis:6379/1")

app = Celery("crispr_worker", broker=BROKER, backend=BACKEND, include=["tasks"])
app.conf.update(
    task_serializer="json",
    result_serializer="json",
    accept_content=["json"],
    task_default_queue="search",
    task_acks_late=True,               # re-deliver if the worker dies mid-scan
    task_reject_on_worker_lost=True,
    worker_prefetch_multiplier=1,      # long tasks: don't hoard messages
    result_expires=24 * 3600,
    result_extended=True,
    task_track_started=True,           # exposes STARTED state to the API
    broker_transport_options={"visibility_timeout": 3600},
    timezone="UTC",
)


@worker_ready.connect
def _preload_index(**_):
    """Load the multi-GB index once at boot (not on first request)."""
    import crispr_engine

    crispr_engine.load_index(os.environ["CRISPR_INDEX_DIR"])

    # Same reasoning for the scoring model: pay for it at boot, and find out
    # here rather than inside the first user's request whether it is there.
    import model_runtime

    model_runtime.preload()
