"""Job lifecycle tests for the async router.

The four scenarios the handover asks for -- duplicate submission, failed-job
retry, status mapping, SSE completion -- plus the one that would have caught
the bug we actually hit in production: a claim key left behind when the
publish fails, which pins a job in QUEUED for the whole 24-hour TTL.
"""
from __future__ import annotations

import json
from dataclasses import replace

import pytest

SEARCH = "/api/v1/grna/search"
BATCH = "/api/v1/grna/search/batch"
JOB = "/api/v1/grna/jobs/{}"
GUIDE = "GAGTCCGAGCAGAAGAAGAA"


# ----------------------------------------------------------- submission

def test_submission_is_accepted_and_published(submit, celery):
    job_id, response = submit()
    assert response.status_code == 202
    assert response.json()["status"] == "QUEUED"
    assert len(celery.published) == 1
    published = celery.published[0]
    assert published["task_id"] == job_id
    assert published["args"] == [GUIDE, 3]


def test_identical_submissions_share_one_job(submit, celery):
    """Content-addressed ids coalesce duplicate work."""
    first, _ = submit()
    second, response = submit()
    assert first == second
    assert len(celery.published) == 1, "the second request must not republish"
    assert response.json()["cached"] is False  # still running, not a cached result


def test_mismatch_limit_is_part_of_the_identity(submit, celery):
    """Same guide at a different limit is a different search, not a cache hit."""
    three, _ = submit(max_mismatch=3)
    four, _ = submit(max_mismatch=4)
    assert three != four
    assert len(celery.published) == 2


def test_cache_identity_includes_reference_and_scorer(monkeypatch):
    from app.config import settings
    from app.routers import grna
    from app.schemas import GrnaQuery

    query = GrnaQuery(query=GUIDE, max_mismatch=3)
    original = grna._job_id(query)
    monkeypatch.setattr(grna, "settings", replace(settings, assembly="toy"))
    assert grna._job_id(query) != original
    monkeypatch.setattr(grna, "settings", replace(settings, index_id="new-index"))
    assert grna._job_id(query) != original
    # Relative to the current default, not a literal: the default is bumped
    # whenever the result shape changes, and a literal equal to it would make
    # this assertion silently vacuous.
    monkeypatch.setattr(grna, "settings",
                        replace(settings, scoring_version=settings.scoring_version + 1))
    assert grna._job_id(query) != original


def test_finished_job_is_served_from_cache(submit, states, celery):
    job_id, _ = submit()
    states[job_id] = ("SUCCESS", {"n_hits": 2})
    _, response = submit()
    assert response.json() == {"job_id": job_id, "status": "DONE", "cached": True,
                               "status_url": response.json()["status_url"]}
    assert len(celery.published) == 1, "a cached result must not be recomputed"


def test_failed_job_can_be_resubmitted(submit, states, celery):
    """A failure must not be cached behind its claim key for 24 hours."""
    job_id, _ = submit()
    states[job_id] = ("FAILURE", RuntimeError("engine died"))

    resubmitted, response = submit()
    assert resubmitted == job_id
    assert response.json()["status"] == "QUEUED"
    assert len(celery.published) == 2, "the retry must reach the broker"


def test_claim_key_is_released_when_publishing_fails(submit, client, celery):
    """Regression: the claim key is written before send_task.

    When the publish raises -- a broker outage, or the kombu/redis-py version
    clash we hit -- the key survives for the full TTL while no task exists.
    Every later submission of the same guide is then told the job is already
    queued, and it stays QUEUED forever.  The key must not outlive a failed
    publish.
    """
    celery.fail_with = RuntimeError("broker unreachable")
    try:
        response = client.post(SEARCH, json={"query": GUIDE, "max_mismatch": 3})
    except RuntimeError:
        pass          # propagated to the server as a 500
    else:
        assert response.status_code >= 500, "a failed publish must not look accepted"

    celery.fail_with = None
    job_id, retry = submit()
    assert retry.json()["status"] == "QUEUED"
    assert len(celery.published) == 1, (
        "the stale claim key blocked the retry: the job is stuck in QUEUED")


# -------------------------------------------------------- status mapping

@pytest.mark.parametrize("celery_state, expected", [
    ("PENDING", "QUEUED"),
    ("RECEIVED", "QUEUED"),
    ("RETRY", "QUEUED"),
    ("STARTED", "RUNNING"),
    ("SUCCESS", "DONE"),
    ("FAILURE", "FAILED"),
    ("REVOKED", "FAILED"),
    ("SOMETHING_NEW", "QUEUED"),   # unknown states must not leak through
])
def test_status_mapping(submit, client, states, celery_state, expected):
    job_id, _ = submit()
    states[job_id] = (celery_state, {"n_hits": 0} if celery_state == "SUCCESS" else None)

    body = client.get(JOB.format(job_id)).json()
    assert body["status"] == expected


def test_done_job_carries_its_result(submit, client, states):
    job_id, _ = submit()
    states[job_id] = ("SUCCESS", {"n_hits": 2, "scoring": {"scoring_version": 3}})

    body = client.get(JOB.format(job_id)).json()
    assert body["status"] == "DONE"
    assert body["result"]["n_hits"] == 2
    assert body["error"] is None


def test_failed_job_carries_its_error(submit, client, states):
    job_id, _ = submit()
    states[job_id] = ("FAILURE", ValueError("query must be exactly 20 nt"))

    body = client.get(JOB.format(job_id)).json()
    assert body["status"] == "FAILED"
    assert "20 nt" in body["error"]
    assert body["result"] is None


def test_unknown_job_is_not_invented(client):
    assert client.get(JOB.format("0" * 32)).status_code == 404


# ------------------------------------------------------------------ SSE

def test_sse_reports_completion(submit, client, states):
    job_id, _ = submit()
    states[job_id] = ("SUCCESS", {"n_hits": 1})

    with client.stream("GET", JOB.format(job_id) + "/events") as stream:
        assert stream.status_code == 200
        assert stream.headers["content-type"].startswith("text/event-stream")
        body = "".join(stream.iter_text())

    assert "event: status" in body
    assert "event: result" in body
    payload = json.loads(body.split("event: result\ndata: ")[1].strip())
    assert payload["status"] == "DONE"
    assert payload["result"]["n_hits"] == 1


def test_sse_reports_failure_and_closes(submit, client, states):
    job_id, _ = submit()
    states[job_id] = ("FAILURE", RuntimeError("engine died"))

    with client.stream("GET", JOB.format(job_id) + "/events") as stream:
        body = "".join(stream.iter_text())

    assert "event: result" in body
    payload = json.loads(body.split("event: result\ndata: ")[1].strip())
    assert payload["status"] == "FAILED"
    assert "engine died" in payload["error"]


def test_sse_status_event_omits_the_payload(submit, client, states):
    """Progress events are sent repeatedly; the result must not ride along."""
    job_id, _ = submit()
    states[job_id] = ("SUCCESS", {"n_hits": 1})

    with client.stream("GET", JOB.format(job_id) + "/events") as stream:
        body = "".join(stream.iter_text())

    status_line = body.split("event: status\ndata: ")[1].split("\n")[0]
    assert "result" not in json.loads(status_line)


def test_sse_for_unknown_job_is_404(client):
    assert client.get(JOB.format("0" * 32) + "/events").status_code == 404


def test_sse_closes_after_configured_timeout(submit, client, monkeypatch):
    from dataclasses import replace
    from app.config import settings
    from app.routers import grna

    job_id, _ = submit()
    monkeypatch.setattr(grna, "settings", replace(settings, sse_max_duration_s=0))
    with client.stream("GET", JOB.format(job_id) + "/events") as stream:
        body = "".join(stream.iter_text())
    assert "event: timeout" in body


# ------------------------------------------------------------- readiness

def test_healthz_is_liveness_and_readyz_checks_redis(client):
    assert client.get("/healthz").json() == {"status": "ok"}
    assert client.get("/readyz").json() == {"status": "ready"}


def test_readyz_returns_503_when_redis_is_unavailable(client, monkeypatch):
    async def unavailable():
        raise OSError("Redis unavailable")

    monkeypatch.setattr(client.app.state.redis, "ping", unavailable)
    response = client.get("/readyz")
    assert response.status_code == 503


# ---------------------------------------------------------------- batch

def test_batch_returns_one_job_per_query(client, celery):
    queries = [{"query": "A" * 20, "max_mismatch": 3},
               {"query": "C" * 20, "max_mismatch": 3},
               {"query": "G" * 20, "max_mismatch": 2}]
    response = client.post(BATCH, json={"queries": queries})

    assert response.status_code == 202
    body = response.json()
    assert len(body) == 3
    assert len({job["job_id"] for job in body}) == 3
    assert len(celery.published) == 3


def test_batch_deduplicates_within_one_request(client, celery):
    """The same guide twice in one batch is one search, not two.

    The claim is an atomic SET NX, so the concurrent gather must still let
    exactly one caller publish.
    """
    query = {"query": GUIDE, "max_mismatch": 3}
    body = client.post(BATCH, json={"queries": [query, query]}).json()

    assert body[0]["job_id"] == body[1]["job_id"]
    assert len(celery.published) == 1


def test_batch_is_bounded(client, celery):
    queries = [{"query": GUIDE, "max_mismatch": 3}] * 101
    assert client.post(BATCH, json={"queries": queries}).status_code == 422
    assert celery.published == []


# ------------------------------------------------------------ validation

@pytest.mark.parametrize("query, reason", [
    ("GAGTCCGAGCAGAAGAAGA", "19 nt"),
    ("GAGTCCGAGCAGAAGAAGAAA", "21 nt"),
    ("GAGTCCGAGCAGAAGAAGAN", "ambiguous base"),
    ("GAGTCCGAGCAGAAGAAG A", "whitespace inside"),
    ("", "empty"),
])
def test_malformed_guides_are_rejected(client, celery, query, reason):
    response = client.post(SEARCH, json={"query": query, "max_mismatch": 3})
    assert response.status_code == 422, reason
    assert celery.published == [], "nothing may be queued for a rejected guide"


@pytest.mark.parametrize("max_mismatch", [-1, 5, 100])
def test_mismatch_limit_is_bounded(client, celery, max_mismatch):
    response = client.post(SEARCH, json={"query": GUIDE, "max_mismatch": max_mismatch})
    assert response.status_code == 422
    assert celery.published == []


def test_guide_is_normalised_before_hashing(client, celery):
    """Case and surrounding whitespace must not create a second job."""
    client.post(SEARCH, json={"query": GUIDE, "max_mismatch": 3})
    response = client.post(SEARCH, json={"query": f"  {GUIDE.lower()}  ", "max_mismatch": 3})

    assert response.status_code == 202
    assert len(celery.published) == 1


def test_expired_claim_preserves_retained_result(submit, client, states):
    job_id, _ = submit()
    states[job_id] = ('SUCCESS', {'n_hits': 2})
    client.portal.call(client.app.state.redis.delete, f'job:{job_id}')
    response = client.get(JOB.format(job_id))
    assert response.status_code == 200
    assert response.json()['status'] == 'DONE'
    with client.stream('GET', JOB.format(job_id) + '/events') as stream:
        assert 'event: result' in ''.join(stream.iter_text())


def test_resubmit_after_claim_expiry_reuses_result(submit, client, states, celery):
    job_id, _ = submit()
    states[job_id] = ('SUCCESS', {'n_hits': 2})
    client.portal.call(client.app.state.redis.delete, f'job:{job_id}')
    _, response = submit()
    assert response.json()['cached'] is True
    assert len(celery.published) == 1


def test_expired_claim_and_result_returns_404_and_can_resubmit(submit, client, states, celery):
    job_id, _ = submit()
    client.portal.call(client.app.state.redis.delete, f'job:{job_id}')
    states.pop(job_id, None)
    assert client.get(JOB.format(job_id)).status_code == 404
    _, response = submit()
    assert response.json()['status'] == 'QUEUED'
    assert len(celery.published) == 2


def test_expired_claim_does_not_republish_running_job(submit, client, states, celery):
    job_id, _ = submit()
    states[job_id] = ('STARTED', None)
    client.portal.call(client.app.state.redis.delete, f'job:{job_id}')
    _, response = submit()
    assert response.json()['status'] == 'RUNNING'
    assert len(celery.published) == 1
