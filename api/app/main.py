from contextlib import asynccontextmanager

import redis.asyncio as aioredis
from celery import Celery
from fastapi import FastAPI

from app.config import settings
from app.routers import grna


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


app = FastAPI(title="gRNA Off-Target Orchestrator", version="1.0.0", lifespan=lifespan)
app.include_router(grna.router, prefix="/api/v1/grna", tags=["grna"])


@app.get("/healthz", include_in_schema=False)
async def healthz():
    return {"status": "ok"}
