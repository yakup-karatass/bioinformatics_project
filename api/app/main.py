import asyncio
from contextlib import asynccontextmanager
from pathlib import Path

import redis.asyncio as aioredis
from celery import Celery
from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.staticfiles import StaticFiles

from app.config import settings
from app.routers import design, grna


@asynccontextmanager
async def lifespan(app: FastAPI):
    # One shared async connection pool + one Celery publisher for the whole process.
    app.state.redis = aioredis.from_url(settings.redis_url, decode_responses=True, max_connections=100)
    app.state.celery = Celery("crispr_api", broker=settings.broker_url, backend=settings.result_backend)
    app.state.celery.conf.update(task_serializer="json", accept_content=["json"], result_serializer="json")
    try:
        yield
    finally:
        await app.state.redis.aclose()


app = FastAPI(title="gRNA Off-Target Orchestrator", version="1.1.0", lifespan=lifespan)

# The bundled page is served from this same app, so it needs no CORS at all.
# These origins only matter for a separate dev server (a React/Vite run, say);
# tighten the list before anything is deployed.
app.add_middleware(
    CORSMiddleware,
    allow_origins=["http://localhost:5173", "http://localhost:3000"],
    allow_methods=["GET", "POST"],
    allow_headers=["*"],
)

app.include_router(grna.router, prefix="/api/v1/grna", tags=["grna"])
app.include_router(design.router, prefix="/api/v1/grna", tags=["design"])


@app.get("/healthz", include_in_schema=False)
async def healthz():
    """Liveness: the API process is responsive; dependency-free by design."""
    return {"status": "ok"}


@app.get("/readyz", include_in_schema=False)
async def readyz():
    """Readiness: Redis is reachable, so the API can accept and track jobs."""
    try:
        if await asyncio.wait_for(app.state.redis.ping(), timeout=2.0):
            return {"status": "ready"}
    except Exception:  # noqa: BLE001 - health endpoint must report unavailable
        pass
    raise HTTPException(status_code=503, detail="Redis is unavailable")


# Mounted last so it cannot shadow the API routes above.  Guarded because the
# worker image does not ship the page.
STATIC_DIR = Path(__file__).resolve().parent / "static"
if STATIC_DIR.is_dir():
    app.mount("/", StaticFiles(directory=STATIC_DIR, html=True), name="ui")
