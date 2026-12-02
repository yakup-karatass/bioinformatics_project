# Handover for Büşra

> **Yakup's reliability pass (2026-11-26):** all declared runtime, test and
> ML dependencies were checked; the CPU ML environment is installed and the
> test manifest now includes Starlette's required `httpx2`. Backend fixes add
> assembly/index/scoring-aware cache keys, Redis readiness, bounded SSE with
> keep-alives, accurate model availability on zero-hit searches, and ONNX
> output-shape checks. All 51 tests pass. See
> [YAKUP_RELIABILITY_REPORT.md](YAKUP_RELIABILITY_REPORT.md) for verification
> boundaries and remaining work.

> The full live toy pipeline has now also passed on Yakup's CachyOS Docker
> host: API readiness, Redis, Celery, the native engine and ONNX scoring all
> succeeded. Expected four-mismatch toy output was five hits with counts
> `2, 0, 1, 1, 1`, `model_available: true`. The Windows/WSL UI flow remains for
> Büşra to confirm on her computer.

> **Completed.** Items 1 to 3 of "Recommended next work" are done: CFD
> scoring from a versioned table, API tests covering duplicate submission,
> failed-job retry, status mapping and SSE, and the Docker acceptance run.
> Item 4, persistent job storage, is still open and is carried into
> `HANDOVER_YAKUP.md`. Everything else here still applies: the environment
> notes, the operational details, the safe-change checklist. The result
> contract has gained fields, which `HANDOVER_YAKUP.md` lists.

## Current state

Yakup's backend/scoring portion is complete in this branch:

- The C++ SeqAn3 engine searches both strands for 20-nt SpCas9 targets with an
  NGG PAM and 0--4 substitutions.
- FastAPI submits content-addressed Celery jobs and exposes status/SSE routes.
- Worker results originally carried per-hit MIT scores (`mit_score`) plus
  aggregate `scoring.mit_guide_specificity`. Since then three scorers run on
  every hit: MIT, CFD and the trained model, with `alignment`, `attention`,
  `index_id` and `searched_contigs` alongside them. `HANDOVER_YAKUP.md` has
  the current contract.
- `tests/test_scoring.py` gives dependency-free regression coverage for the
  scoring formulas and validation.
- `tests/test_result_contract.py` pins the exact key sets of a scan result to
  `SCORING_VERSION`, so a field cannot be added to the response without the
  version bump that keeps old cached results from being served in the new
  shape. It stubs the compiled engine and the ONNX runtime, so it needs
  nothing beyond `requirements-dev.txt`. `tests/test_api_jobs.py` covers the job
  lifecycle; the suite is 51 tests and needs no services running.
- `scripts/setup_cachyos.sh` bootstraps CachyOS dependencies, the project-local
  Python 3.11 environment, SeqAn3, and the native build.

## What to run first

```bash
bash scripts/setup_cachyos.sh
```

Validated locally on CachyOS:

- SeqAn3 v3.3.0 native build succeeds with GCC 16.
- The toy genome test passes: both orientations, PAM filtering, 0--4 mismatch
  ground truth, bad input handling, and repeated-search memory check.
- The Celery task was invoked against the compiled engine and emitted MIT result
  fields correctly.
- FastAPI imports, validates a guide, and returns `200` from `/healthz`.
- Docker images built successfully. The toy index was written to the Docker
  volume; Redis became healthy; API and worker started; and Celery reported
  itself ready after loading the index.
- A real Docker request with `max_mismatch=3` returned the expected four toy
  hits. A second request with `max_mismatch=4` returned five hits and correctly
  labelled the data source as `assembly: "toy"`.
- Runtime requirement pins pass `pip check`; FastAPI is pinned at 0.162.0 to
  avoid the old vulnerable Starlette 0.38.x dependency line.

## Büşra's environment and first run

### Windows computer: use WSL2 and Docker Desktop

Use WSL2 (Ubuntu) with Docker Desktop's WSL Integration enabled. Keep the
repository under the WSL Linux filesystem, for example
`~/bioinformatics_project`, rather than `/mnt/c/...`. The C++/SeqAn3 engine is
Linux-toolchain code; do not attempt a native MSVC/Visual Studio build.

The full Windows guide, including Docker Desktop settings, PowerShell syntax,
and optional WSL native-build commands, is in [README.md](README.md).

### Minimum Docker acceptance run

Run from the repository root after `docker version` shows both Client and
Server:

```bash
python3 scripts/prepare_fasta.py toy
docker compose build
FASTA_NAME=toy.fa docker compose --profile tools run --rm index-builder
CRISPR_ASSEMBLY=toy CRISPR_INDEX_ID=toy-v1 docker compose up -d --force-recreate redis api worker
curl -s http://localhost:8000/healthz
curl -i http://localhost:8000/readyz
```

Then submit a four-mismatch toy search. It must finish as `DONE` with
`assembly: "toy"`, `n_hits: 5`, and mismatch counts `2, 0, 1, 1, 1` for
0--4 mismatches. The complete commands and expected JSON are in the README.

## Operational details that are easy to miss

- The genome index is stored in Docker's `genome_index` volume, not in Git.
  Always run `index-builder` after changing FASTA files, SeqAn3, or index-format
  code. Rebuild the worker image after changing `worker/`, `engine/`, or its
  Dockerfile.
- Set `CRISPR_ASSEMBLY=toy` for the toy index. For chr22 or full reference
  index runs, set it to `GRCh38` or use the default. The value is metadata only;
  it does not select an index.
- Job IDs are content-addressed from query, mismatch limit, `CRISPR_ASSEMBLY`,
  `CRISPR_INDEX_ID` and `CRISPR_SCORING_VERSION`. Set a new index ID whenever
  the contents of the mounted index volume change. These values separate cache
  entries; they do not build or select the genome index.
- `/healthz` is liveness. `/readyz` checks Redis and returns HTTP 503 if the
  API cannot accept and track jobs. SSE sends keep-alives and closes after
  `SSE_MAX_DURATION_S` (900 seconds by default); clients can poll or reconnect.
- `docker compose down` stops services but preserves the Redis and genome-index
  volumes. `docker compose down -v` deletes both the index and cached results;
  rebuild the index afterward.
- After changing root `requirements.txt`, rebuild and recreate the affected
  container. Rebuild both API and worker if unsure.
- The API is exposed at `http://localhost:8000`; liveness is `/healthz` and
  readiness is `/readyz`.
  Worker diagnostics: `docker compose logs --tail=100 worker`.

## Result contract

Completed job results contain:

```json
{
  "scoring": {
    "models": ["MIT (Hsu et al. 2013)", "CFD (Doench et al. 2016)"],
    "scoring_version": 4,
    "cfd_table_version": "nbt.3437-CFD",
    "model_available": true,
    "mit_guide_specificity": 95.8
  },
  "hits": [{
    "target": "...", "mismatches": 2, "mit_score": 3.71,
    "cfd_score": 0.62, "model_score": 0.47,
    "attention": ["20 per-position weights"]
  }]
}
```

`target` is always in guide 5'->3' orientation, including reverse-strand hits;
this is essential for the position-specific MIT calculation. Exact matches are
not counted as off-target risk when calculating guide specificity.

`assembly` is reported from `CRISPR_ASSEMBLY` (default `GRCh38`). Set it to
`toy` for the synthetic validation index so result metadata remains truthful.
Set `CRISPR_INDEX_ID` to a new value when rebuilding an index with different
contents, and keep `CRISPR_SCORING_VERSION` the same in API and worker. Compose
provides shared defaults for these values.

For the full score interpretation and model evaluation, read
[`CURRENT_PROJECT_REPORT2.md`](CURRENT_PROJECT_REPORT2.md).

For a toy-volume Docker run, rebuild and start the worker as follows:

```bash
docker compose build api worker
CRISPR_ASSEMBLY=toy docker compose up -d --force-recreate api worker
```

Rebuild both API and worker after dependency changes in root `requirements.txt`.

## Büşra's next steps

1. Review Yakup's reliability changes and keep the runtime, test and ML
   environments separate as documented in `README.md`.
2. Check the Windows/WSL UI flow: gene design, batch submission, status
   handling and result rendering against the updated API contract. The live
   Docker toy backend pipeline has already passed on Yakup's CachyOS host.
3. Decide whether the project needs durable job/audit history beyond Redis TTLs.
   If it does, agree on PostgreSQL or another store and implement it end to end.
4. Confirm the delivery reference (toy, chr22 or full GRCh38), review the
   observed compiler/Redis warnings before production use, and record the
   results in the handover. Full GRCh38 indexing needs more than 100 GB peak
   RAM.

After completing these items, commit and push Büşra's work to the `busra`
branch and notify Yakup. Yakup will review it, rerun the relevant checks and
bring the completed changes into `yakup` before continuing development there.

## Safe change checklist

1. Read `README.md`, `CURRENT_PROJECT_REPORT.md`, and this handover before
   changing architecture or dependencies.
2. Keep direct runtime dependencies exact-pinned. Run `pip check` and a
   vulnerability audit after upgrades; rebuild affected Docker images.
   `requirements.txt` pins the pybind11 version used by the native engine; do
   not install an arbitrary newer pybind11 only in the Docker builder.
3. Run the native toy test after changing search/index/scoring code.
4. Run the Docker acceptance test before declaring a feature complete.
5. Never commit `data/`, `build/`, `.deps/`, virtual environments, generated
   `.so` files, Docker volumes, or `.env` secrets. The ignore files cover these
   paths already.

## Important constraints

- Full GRCh38 indexing requires more than 100 GB peak RAM; use chr22 or the toy
  genome on a 16 GB computer.
- The worker uses Celery's threads pool deliberately so all threads share one
  loaded index. Do not change it to a prefork pool without budgeting one index
  copy per process.
- Treat MIT scores as research-ranking outputs, not clinical predictions.

## Yakup Round 2 (2026-12-02)

Your work through `349414a` is merged into local `yakup`. Windows/WSL UI
acceptance and the strict model evaluation are marked complete. The prototype
keeps Redis TTL storage, uses chr22 with declared search scope, and retains
committed ONNX artifacts. Yakup implemented fallback to retained Celery results
when claims expire, runtime dependency hashing and the C++ duplicate guard.
See the latest Round 2 section of `YAKUP_RELIABILITY_REPORT.md` for evidence
and final closeout status. Additional datasets, bulges/non-NGG PAMs and
production deployment tuning remain future work.
