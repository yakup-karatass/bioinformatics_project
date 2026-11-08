"""Test fixtures for the API layer.

No Redis and no broker.  The router reaches both through ``app.state``, so a
fake Redis and a recording Celery stub substitute for them cleanly, and the
suite runs in under a second with nothing to start beforehand.  Celery's
``AsyncResult`` is patched where the router imported it, which is what lets a
test say "this job is in state X" without a worker.
"""
from __future__ import annotations

import pathlib
import sys

import fakeredis.aioredis
import pytest
from fastapi.testclient import TestClient

# Nothing here is installed as a package, so both import roots are added by
# hand: the repository root for ``worker.scoring`` (test_scoring.py), and
# api/ for ``app.main``.  This makes a bare ``pytest`` work the same as
# ``python -m pytest``, which only works because it happens to put the
# working directory on the path.
REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
for import_root in (REPO_ROOT, REPO_ROOT / "api"):
    if str(import_root) not in sys.path:
        sys.path.insert(0, str(import_root))


class CeleryStub:
    """Records publishes instead of making them, and can be told to fail."""

    def __init__(self) -> None:
        self.published: list[dict] = []
        self.fail_with: Exception | None = None

    def send_task(self, name, args=None, task_id=None, queue=None, **kwargs):
        if self.fail_with is not None:
            raise self.fail_with
        self.published.append(
            {"name": name, "args": args, "task_id": task_id, "queue": queue})


@pytest.fixture
def states() -> dict[str, tuple[str, object]]:
    """job_id -> (celery state, result).  Tests write into this directly."""
    return {}


@pytest.fixture
def celery() -> CeleryStub:
    return CeleryStub()


@pytest.fixture
def client(monkeypatch, states, celery):
    from app.main import app as fastapi_app
    from app.routers import grna

    class FakeAsyncResult:
        def __init__(self, job_id, app=None):
            self.state, self.result = states.get(job_id, ("PENDING", None))

    monkeypatch.setattr(grna, "AsyncResult", FakeAsyncResult)

    with TestClient(fastapi_app) as test_client:
        # Replace what lifespan built.  The real client is lazy and was never
        # used, so nothing was connected and nothing leaks.
        fastapi_app.state.redis = fakeredis.aioredis.FakeRedis(decode_responses=True)
        fastapi_app.state.celery = celery
        yield test_client


@pytest.fixture
def submit(client):
    """POST a guide and return (job_id, response)."""
    def _submit(query="GAGTCCGAGCAGAAGAAGAA", max_mismatch=3):
        response = client.post("/api/v1/grna/search",
                               json={"query": query, "max_mismatch": max_mismatch})
        body = response.json()
        return body.get("job_id"), response
    return _submit
