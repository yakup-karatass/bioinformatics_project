"""Gene -> candidate guides.

The search router answers "where else could this guide cut?".  This one
answers the question that comes first: given a gene, which guides are worth
considering at all.  A client typically calls this, lets the user pick a
candidate, then posts that candidate's spacer to /api/v1/grna/search.

Ensembl lookups are blocking network calls, so they run in a worker thread
rather than on the event loop.  They are fast enough (a second or two) not to
need the job/queue machinery the off-target scan uses.
"""
from fastapi import APIRouter, HTTPException
from fastapi.concurrency import run_in_threadpool
from pydantic import BaseModel, Field, field_validator

from app.guide_design import design

router = APIRouter()


class DesignQuery(BaseModel):
    gene: str = Field(..., description="gene symbol", examples=["HBB"])
    limit: int = Field(20, ge=1, le=200)
    whole_locus: bool = Field(
        False, description="scan introns as well as canonical exons")

    @field_validator("gene")
    @classmethod
    def _check(cls, value: str) -> str:
        value = value.strip().upper()
        if not value or not value.replace("-", "").replace(".", "").isalnum():
            raise ValueError("gene symbol must be alphanumeric")
        return value


@router.post("/design")
async def design_guides(body: DesignQuery):
    try:
        return await run_in_threadpool(
            design, body.gene, body.limit, body.whole_locus)
    except RuntimeError as error:
        # Ensembl returns 400 for an unknown symbol, which is the user's
        # mistake rather than ours.
        message = str(error)
        status = 404 if "400" in message or "not found" in message.lower() else 502
        raise HTTPException(status, message) from error
