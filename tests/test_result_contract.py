"""Pins the shape of a scan result to ``SCORING_VERSION``.

Results are cached in Redis under a job id derived from the query plus the
scoring version.  If a field is added to the task's return value without
bumping the version, a client that asks for the same guide again is handed a
result from the *old* build, which no longer has the fields the interface
reads.  That happened once already: ``index_id`` and ``searched_contigs``
were added, the version stayed the same, and the interface failed with
``KeyError: 'index_id'`` on a guide that had been searched earlier.

So the key sets below are written out in full.  Changing the result shape
makes this test fail, and the only way to make it pass is to bump both the
version and the expectation here -- which is the reminder that was missing.

The task is exercised without Celery infrastructure, a compiled engine or
onnxruntime: ``crispr_engine`` and ``model_runtime`` are replaced by stubs,
so the test runs on ``requirements-dev.txt`` alone and takes milliseconds.
"""
from __future__ import annotations

import os
import pathlib
import sys
import types

import pytest

# Bump this together with SCORING_VERSION in worker/tasks.py whenever the key
# sets below change.
EXPECTED_SCORING_VERSION = 4

TOP_LEVEL_KEYS = {
    "query",
    "max_mismatch",
    "assembly",
    "index_id",
    "searched_contigs",
    "coordinate_system",
    "n_hits",
    "hits_by_mismatch",
    "scoring",
    "elapsed_s",
    "hits",
}

SCORING_KEYS = {
    "models",
    "scoring_version",
    "cfd_table_version",
    "model_available",
    "mit_guide_specificity",
    "note",
}

# What the engine supplies, plus what the task adds.
ENGINE_HIT_KEYS = {
    "chrom",
    "start",
    "end",
    "strand",
    "mismatches",
    "target",
    "pam",
}
HIT_KEYS = ENGINE_HIT_KEYS | {
    "mit_score",
    "cfd_score",
    "alignment",
    "model_score",
    "attention",
}

GUIDE = "GAGTCCGAGCAGAAGAAGAA"

# Two sites at different mismatch counts, so hits_by_mismatch is not trivially
# a single bucket.
FAKE_HITS = [
    {"chrom": "22", "start": 1000, "end": 1020, "strand": "+",
     "mismatches": 0, "target": "GAGTCCGAGCAGAAGAAGAA", "pam": "AGG"},
    {"chrom": "22", "start": 5000, "end": 5020, "strand": "-",
     "mismatches": 2, "target": "GAGTCCGAGCAGAAGAATTA", "pam": "TGG"},
]

ENV_VARS = (
    "CRISPR_SCORING_VERSION",
    "CRISPR_ASSEMBLY",
    "CRISPR_INDEX_ID",
    "CRISPR_INDEX_CONTIGS",
)


class EngineStub:
    """Stands in for the pybind11 module.  Returns copies, like the real one."""

    def __init__(self) -> None:
        self.hits: list[dict] = [dict(h) for h in FAKE_HITS]

    def search_offtargets(self, query, max_mismatch):  # noqa: ARG002
        return [dict(h) for h in self.hits]


class ModelStub:
    """Stands in for model_runtime, with the real one's return convention."""

    def __init__(self, loaded: bool = True) -> None:
        self.loaded = loaded

    def available(self):
        return self.loaded

    def score_pairs(self, guides, targets):  # noqa: ARG002
        if not self.loaded:
            return None, None
        n = len(guides)
        return [0.5] * n, [[0.05] * 20 for _ in range(n)]


@pytest.fixture(scope="module")
def _tasks_module():
    """Import worker/tasks.py once, with stubbed dependencies and a clean env.

    ``worker/`` goes on sys.path because tasks.py imports its siblings flatly
    (``from scoring import ...``), the way the worker container runs it.  The
    environment is cleared first so the module picks up the defaults written
    in the code rather than whatever the developer happens to have exported;
    SCORING_VERSION is read at import, so this has to happen here and not in
    the test body.

    The import is done once rather than per test because Celery registers the
    task by name: a second import of tasks.py gets a new module object but the
    *first* module's function back out of the registry, so per-test re-imports
    would silently keep running against the first test's stubs.
    """
    worker_dir = pathlib.Path(__file__).resolve().parents[1] / "worker"
    if str(worker_dir) not in sys.path:
        sys.path.insert(0, str(worker_dir))

    saved_env = {name: os.environ.pop(name, None) for name in ENV_VARS}
    saved_modules = {name: sys.modules.get(name)
                     for name in ("crispr_engine", "model_runtime", "tasks")}

    engine = EngineStub()
    model = ModelStub()
    engine_module = types.ModuleType("crispr_engine")
    engine_module.search_offtargets = engine.search_offtargets
    model_module = types.ModuleType("model_runtime")
    model_module.available = model.available
    model_module.score_pairs = model.score_pairs
    sys.modules["crispr_engine"] = engine_module
    sys.modules["model_runtime"] = model_module
    sys.modules.pop("tasks", None)

    import tasks as tasks_module

    tasks_module._stub_engine = engine
    tasks_module._stub_model = model
    tasks_module._stub_engine_search = engine.search_offtargets
    try:
        yield tasks_module
    finally:
        for name, module in saved_modules.items():
            if module is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = module
        for name, value in saved_env.items():
            if value is not None:
                os.environ[name] = value


@pytest.fixture
def tasks(_tasks_module):
    """The imported module, with the stubs reset to their default behaviour."""
    _tasks_module._stub_engine.hits = [dict(h) for h in FAKE_HITS]
    _tasks_module._stub_model.loaded = True
    _tasks_module.crispr_engine.search_offtargets = (
        _tasks_module._stub_engine_search)
    return _tasks_module


def _run(tasks, query=GUIDE, max_mismatch=3):
    # bind=True, so Celery passes self when the task object is called.
    return tasks.search_offtargets_task(query, max_mismatch)


def test_scoring_version_matches_the_pinned_shape(tasks):
    assert tasks.SCORING_VERSION == EXPECTED_SCORING_VERSION, (
        "worker/tasks.py declares SCORING_VERSION="
        f"{tasks.SCORING_VERSION}, this test expects "
        f"{EXPECTED_SCORING_VERSION}. If the result shape changed, bump both. "
        "If it did not, the version default drifted and cached results from "
        "two different shapes now share a job id."
    )


def test_api_and_worker_agree_on_the_scoring_version(tasks):
    """The job id is built from the API's version, the result carries the
    worker's.  If the two defaults drift apart, a result of one shape is
    cached under a key that claims the other.
    """
    from app.config import settings

    assert settings.scoring_version == tasks.SCORING_VERSION, (
        f"api/app/config.py defaults to {settings.scoring_version}, "
        f"worker/tasks.py to {tasks.SCORING_VERSION}. Both, and the "
        "CRISPR_SCORING_VERSION default in docker-compose.yml, have to move "
        "together."
    )


def test_result_keys_are_exactly_as_pinned(tasks):
    result = _run(tasks)

    assert set(result) == TOP_LEVEL_KEYS, _bump_message("top level", set(result),
                                                        TOP_LEVEL_KEYS)
    assert set(result["scoring"]) == SCORING_KEYS, _bump_message(
        "scoring", set(result["scoring"]), SCORING_KEYS)
    for hit in result["hits"]:
        assert set(hit) == HIT_KEYS, _bump_message("hit", set(hit), HIT_KEYS)

    # The version the caller is told, not just the one the module holds.
    assert result["scoring"]["scoring_version"] == EXPECTED_SCORING_VERSION


def test_zero_hit_result_has_the_same_shape(tasks):
    """A guide with no off-targets must not return a narrower dict.

    The interface reads the same fields either way, and a zero-hit result is
    cached under the same scheme as any other.
    """
    tasks._stub_engine.hits = []
    result = _run(tasks)

    assert set(result) == TOP_LEVEL_KEYS
    assert set(result["scoring"]) == SCORING_KEYS
    assert result["n_hits"] == 0
    assert result["hits"] == []
    # Reported even with nothing to score, so the interface can tell "model
    # off" from "model on and found nothing".
    assert result["scoring"]["model_available"] is True


def test_shape_does_not_change_when_the_model_is_unavailable(tasks):
    """Without the model, the model fields drop out of hits -- by design.

    Pinned here so the difference is a deliberate, documented one rather than
    something discovered through a KeyError in the browser.
    """
    tasks._stub_model.loaded = False
    result = _run(tasks)

    assert set(result) == TOP_LEVEL_KEYS
    assert result["scoring"]["model_available"] is False
    assert "CNN-BiLSTM+attention (this project)" not in result["scoring"]["models"]
    for hit in result["hits"]:
        assert set(hit) == ENGINE_HIT_KEYS | {"mit_score", "cfd_score", "alignment"}


def test_hits_by_mismatch_covers_every_bucket(tasks):
    result = _run(tasks, max_mismatch=3)

    assert set(result["hits_by_mismatch"]) == {0, 1, 2, 3}
    assert result["hits_by_mismatch"][0] == 1
    assert result["hits_by_mismatch"][2] == 1
    assert result["hits_by_mismatch"][1] == 0


@pytest.mark.parametrize(
    ("declared", "expected"),
    [
        ("", None),
        ("   ", None),
        ("22", ["22"]),
        ("chr22", ["22"]),
        ("CHR22, 22", ["22"]),
        ("chr1,chr2,chrX", ["1", "2", "X"]),
        (",,", None),
    ],
)
def test_searched_contigs_normalises_what_the_operator_declared(
        tasks, monkeypatch, declared, expected):
    """The scope label is only honest if chr22 and 22 mean the same contig.

    Hits carry Ensembl-style names, so the declared scope is normalised to
    match them; an empty declaration stays None, which the interface shows as
    an unknown scope rather than as "nothing was searched".
    """
    monkeypatch.setenv("CRISPR_INDEX_CONTIGS", declared)
    assert tasks._searched_contigs() == expected


def test_scope_fields_reach_the_result(tasks, monkeypatch):
    monkeypatch.setenv("CRISPR_INDEX_CONTIGS", "chr22")
    monkeypatch.setenv("CRISPR_INDEX_ID", "chr22-v1")
    monkeypatch.setenv("CRISPR_ASSEMBLY", "GRCh38")
    result = _run(tasks)

    assert result["searched_contigs"] == ["22"]
    assert result["index_id"] == "chr22-v1"
    assert result["assembly"] == "GRCh38"


def test_an_invalid_guide_is_not_retried(tasks):
    """ValueError from the engine must propagate, not enter Celery's retry.

    A malformed guide is never going to succeed on a second attempt, and the
    router turns this into a 4xx rather than a queued job that fails three
    times.
    """
    def _raise(query, max_mismatch):  # noqa: ARG001
        raise ValueError("guide must be 20 nt")

    tasks.crispr_engine.search_offtargets = _raise
    with pytest.raises(ValueError):
        _run(tasks)


def _bump_message(level: str, actual: set[str], expected: set[str]) -> str:
    added = sorted(actual - expected)
    removed = sorted(expected - actual)
    return (
        f"the {level} keys of a scan result changed "
        f"(added: {added or 'none'}, removed: {removed or 'none'}).\n"
        "A client asking for a guide it searched before is served the cached "
        "old shape, so this is a breaking change:\n"
        "  1. bump SCORING_VERSION in worker/tasks.py (and "
        "CRISPR_SCORING_VERSION wherever it is set),\n"
        "  2. update the key sets and EXPECTED_SCORING_VERSION in this file,\n"
        "  3. note the new field in PROJECT_SUMMARY.md's response contract."
    )
