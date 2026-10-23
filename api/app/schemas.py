from typing import Any, Literal

from pydantic import BaseModel, Field, field_validator


class GrnaQuery(BaseModel):
    query: str = Field(..., description="20-nt protospacer (without PAM)", examples=["GAGTCCGAGCAGAAGAAGAA"])
    max_mismatch: int = Field(3, ge=0, le=4)

    @field_validator("query")
    @classmethod
    def _check(cls, v: str) -> str:
        v = v.strip().upper()
        if len(v) != 20 or set(v) - set("ACGT"):
            raise ValueError("query must be exactly 20 nt of A/C/G/T")
        return v


class BatchQuery(BaseModel):
    queries: list[GrnaQuery] = Field(..., min_length=1, max_length=100)


class JobAccepted(BaseModel):
    job_id: str
    status: Literal["QUEUED", "RUNNING", "DONE", "FAILED"]
    cached: bool = False
    status_url: str


class JobStatus(BaseModel):
    job_id: str
    status: Literal["QUEUED", "RUNNING", "DONE", "FAILED"]
    result: dict[str, Any] | None = None
    error: str | None = None
