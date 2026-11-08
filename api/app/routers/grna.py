"""Async router. Patterns used:

* 202 Accepted + job resource (never block a request on a multi-second genome scan).
* Content-addressed job ids (sha256 of query+mismatch) => idempotent submission & request coalescing:
  identical concurrent requests share a single Celery task; finished results are served from cache.
* Atomic `SET NX` in Redis (async client) decides who publishes - no race, no duplicate work.
* Celery's publish/result calls are synchronous I/O -> pushed to a worker thread (anyio) so the
  event loop is never blocked.
* Fan-out batch submission with asyncio.gather; SSE endpoint for push-style progress.
"""
import asyncio
import hashlib
import json

from celery.result import AsyncResult
from fastapi import APIRouter, HTTPException, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import StreamingResponse

from app.config import settings
from app.schemas import BatchQuery, GrnaQuery, JobAccepted, JobStatus

router = APIRouter()

_STATE = {"PENDING": "QUEUED", "RECEIVED": "QUEUED", "RETRY": "QUEUED", "STARTED": "RUNNING",
          "SUCCESS": "DONE", "FAILURE": "FAILED", "REVOKED": "FAILED"}


def _job_id(q: GrnaQuery) -> str:
    return hashlib.sha256(f"{q.query}:{q.max_mismatch}".encode()).hexdigest()[:32]


def _fetch(celery, job_id: str) -> JobStatus:
    """Blocking (Redis result backend I/O) - always call via run_in_threadpool."""
    r = AsyncResult(job_id, app=celery)
    status = _STATE.get(r.state, "QUEUED")
    if status == "DONE":
        return JobStatus(job_id=job_id, status=status, result=r.result)
    if status == "FAILED":
        return JobStatus(job_id=job_id, status=status, error=str(r.result))
    return JobStatus(job_id=job_id, status=status)


async def _submit(request: Request, q: GrnaQuery, _retries: int = 1) -> JobAccepted:
    rds, celery = request.app.state.redis, request.app.state.celery
    job_id = _job_id(q)
    url = str(request.url_for("get_job", job_id=job_id))

    # Atomic claim: only the first caller publishes; everyone else just gets the same job id.
    claimed = await rds.set(f"job:{job_id}", "1", nx=True, ex=settings.job_ttl_s)
    if claimed:
        try:
            await run_in_threadpool(
                celery.send_task, settings.task_name, args=[q.query, q.max_mismatch],
                task_id=job_id, queue=settings.queue,
            )
        except Exception:
            # The claim only means something if a task was actually published.
            # Left behind, it tells every later submission of this guide that
            # the job is already queued, and nothing is ever going to run it:
            # the job reads QUEUED until the 24-hour TTL expires.
            await rds.delete(f"job:{job_id}")
            raise HTTPException(503, "could not queue the search; please retry")
        return JobAccepted(job_id=job_id, status="QUEUED", status_url=url)

    st = await run_in_threadpool(_fetch, celery, job_id)
    if st.status == "FAILED" and _retries > 0:  # allow resubmission of failed jobs
        await rds.delete(f"job:{job_id}")
        # Bounded: two callers can both see FAILED and both clear the claim, and
        # an unbounded retry would let them chase each other.
        return await _submit(request, q, _retries - 1)
    return JobAccepted(job_id=job_id, status=st.status, cached=st.status == "DONE", status_url=url)


@router.post("/search", response_model=JobAccepted, status_code=202)
async def submit(request: Request, body: GrnaQuery):
    return await _submit(request, body)


@router.post("/search/batch", response_model=list[JobAccepted], status_code=202)
async def submit_batch(request: Request, body: BatchQuery):
    return await asyncio.gather(*(_submit(request, q) for q in body.queries))


@router.get("/jobs/{job_id}", response_model=JobStatus)
async def get_job(request: Request, job_id: str):
    if not await request.app.state.redis.exists(f"job:{job_id}"):
        raise HTTPException(404, "unknown job")
    return await run_in_threadpool(_fetch, request.app.state.celery, job_id)


@router.get("/jobs/{job_id}/events")
async def job_events(request: Request, job_id: str):
    """Server-Sent Events: pushes status changes, so clients don't have to poll."""
    if not await request.app.state.redis.exists(f"job:{job_id}"):
        raise HTTPException(404, "unknown job")

    async def gen():
        last = None
        while not await request.is_disconnected():
            st = await run_in_threadpool(_fetch, request.app.state.celery, job_id)
            if st.status != last:
                last = st.status
                yield f"event: status\ndata: {st.model_dump_json(exclude={'result'})}\n\n"
            if st.status in ("DONE", "FAILED"):
                yield f"event: result\ndata: {st.model_dump_json()}\n\n"
                return
            await asyncio.sleep(1.0)

    return StreamingResponse(gen(), media_type="text/event-stream", headers={"Cache-Control": "no-cache"})
