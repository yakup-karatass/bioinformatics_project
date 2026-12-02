# Yakup reliability and dependency report

> Current status is in **Round 2 — 2026-12-02** below. The November section
> records the earlier handover and does not describe today's remaining tasks.

**Date:** 2026-11-26

**Work reviewed from:** `busra`

**Requested publication target:** `yakup`
**Scope:** dependency manifests, backend review fixes, API tests, and module
connectivity/reliability.

Docker did not need downloading or reinstalling: the host already had Docker
Client and Engine 29.9.2. The initial socket failure was the workspace sandbox;
the live test ran through host-Docker access.

## Current state

The repository contains a working prototype path from gene lookup through
candidate guide design, queued genome scans, scoring and UI rendering. The
backend, C++ engine and scoring pipeline are implemented. The test suite covers
the API job lifecycle and scoring logic. This pass hardens cache correctness,
health reporting, SSE lifetime and model output handling.

Python dependencies are organized by purpose:

- `requirements.txt`: API/worker runtime, native build support and security
  auditing.
- `requirements-dev.txt`: isolated API/scoring test dependencies.
- `requirements-ml.txt`: PyTorch CPU, pandas, SciPy, scikit-learn, pyBigWig,
  ONNX and ONNX Script for training and analysis.

The ML manifest includes the imports used by `ml/` scripts and pulls in the
runtime manifest. All packages in the ML environment installed successfully.
`requirements-dev.txt` now uses `httpx2`, which the pinned Starlette
`TestClient` expects. The manifests remain separately installed so the large
training stack does not enter production images.

The ML environment targets Python 3.11. SciPy 1.17.1 is the newest compatible
pin available for that interpreter here; SciPy 1.18.1 requires Python 3.12, so
it cannot replace the current pin without changing the documented ML runtime.

## Changes in this pass

- Job IDs now hash the guide, mismatch limit, assembly label, index ID and
  scoring version. Change `CRISPR_INDEX_ID` when the contents of the mounted
  index volume change. Compose supplies the same assembly, index ID and scoring
  version to API and worker.
- `/healthz` remains a process liveness check. New `/readyz` pings Redis and
  returns HTTP 503 if the API cannot accept and track jobs.
- SSE emits keep-alive comments and closes after `SSE_MAX_DURATION_S` (900
  seconds by default), sending a `timeout` event so a client can poll or
  reconnect.
- Zero-hit searches now report ONNX model availability independently of the
  presence of hits.
- ONNX score and attention batch sizes are checked before assigning outputs to
  hits; attention rows must contain 20 positions. Inconsistent graph output
  degrades to MIT/CFD instead of silently producing partially scored results.
- Added regression coverage for cache identity, readiness success/failure and
  SSE timeout. Existing tests continue to cover status, retry, duplicate
  submissions, batch behavior and scoring formulas.

## Verification performed

- Installed all dependencies from `requirements-ml.txt` and
  `requirements-dev.txt` in Python 3.11 virtual environments.
- `pip check` in the ML environment: no broken requirements.
- `pip-audit` found no known vulnerabilities in runtime, development or ML
  dependency manifests. The audit tool could not resolve the custom CPU wheel
  label `torch==2.15.0+cpu` against PyPI's vulnerability database, so that
  specific distribution was not independently audited.
- `pytest tests/ -q`: **51 passed**.
- `docker compose config --quiet`: valid Compose configuration.
- Built the API and worker images with Docker Engine 29.9.2, compiled the
  SeqAn3/pybind11 worker engine, and built a toy index in an isolated Compose
  project (`yakup_acceptance`) so existing Docker volumes stayed untouched.
- `/healthz` and `/readyz` both returned HTTP 200; Redis reported healthy; the
  worker connected to Redis, loaded `offtarget.onnx`, and reported ready.
- Submitted `GAGTCCGAGCAGAAGAAGAA` with `max_mismatch: 4` through the live API.
  The job moved `QUEUED` → `DONE` through Redis/Celery/native engine/ONNX and
  returned `assembly: toy`, `n_hits: 5`, mismatch counts `2, 0, 1, 1, 1`,
  `scoring_version: 3`, `model_available: true`, and all five hits with MIT,
  CFD and model scores plus 20 attention values each. The job ID was
  `38eadb770acdd1f86900c30e380d0865`; aggregate MIT guide specificity was
  `95.7444`.
- Backend source review: API, Redis, Celery, worker scoring and UI endpoint
  paths are connected as documented. The UI currently polls job status; SSE is
  available as an API option.

The test runner's asyncio cross-thread wakeup stalled inside this restricted
execution sandbox. The same tests passed when run through the permitted
external execution path. That stall is an environment limitation, not a test
failure.

## Remaining verification boundary

The API-to-ONNX integration was verified live on this CachyOS Docker host.
The Windows/WSL-specific guide-design/UI flow was not run here; Büşra should
confirm that portability on her Windows setup. The temporary acceptance
containers were stopped after the test; their isolated volumes and built images
remain available for another run.

Non-blocking warnings during the successful run: Docker fell back to its
classic builder because the Buildx CLI plugin is absent; SeqAn3 warned that
GCC 12.2 is below its recommended 12.3 minimum; Redis warned that host
`vm.overcommit_memory` is disabled; and Celery emitted a startup-retry
deprecation warning. The image compiled and the job completed despite these
warnings. Buildx is optional for this single-platform build; the Redis kernel
setting and compiler recommendation should be reviewed before production use.

## Next steps to finish the project

### Required to close the prototype handover

1. Büşra should verify the guide-design, batch, status and result-display UI
   flow on Windows/WSL against the now-live-verified backend.
2. Decide whether Redis TTL-only job history is acceptable. If not, implement
   durable job storage and test restart/expiry behavior.
3. Confirm the delivery reference (toy, chr22 or full GRCh38) and review the
   observed GCC/Redis warnings before any production deployment. Full GRCh38
   indexing needs more than 100 GB peak RAM.
4. When Büşra pushes her completed Windows/WSL and any agreed storage work to
   `busra`, review it, rerun relevant tests, update the handovers, and merge
   the accepted changes into `yakup` before continuing development.

### Best-impact research improvements

5. Evaluate with the GUIDE-seq test guides excluded from CHANGE-seq training;
   the current overlap prevents a fair unseen-guide model comparison.
6. Add independent held-out guides and update the confidence intervals.

### Optional scope expansion

- Add bulge and non-NGG PAM support only if the project scope requires recall
  beyond SpCas9 NGG with 0--4 substitutions.
- Keep chromatin accessibility as contextual UI information unless a future
  evaluation shows it improves ranking.

## Round 2 — 2026-12-02

Pulled `origin/busra` through `349414a` into local `yakup` with a fast-forward.
Reviewed the eight root Markdown documents, including Büşra's Round 2 handover.
The older November sections above record the checks at that date; this section
supersedes their remaining-work list.

### Required to close the prototype handover

- **Windows/WSL UI acceptance: completed by Büşra.** Gene lookup, candidate
  table, single/batch scans, sorting, browser tracks, attention and CSV were
  exercised on chr22 according to her handover.
- **Reference scope: decided.** Deliver a GRCh38 chr22 prototype, explicitly
  declaring `CRISPR_INDEX_ID=chr22` and `CRISPR_INDEX_CONTIGS=22`. It is not a
  complete human-genome safety screen.
- **Job history: Redis TTL only, accepted for the prototype.** Results are
  temporary computations, retained for 24 hours after completion in Celery's
  Redis backend. Users needing a permanent snapshot must export it before
  expiry. Versioned research reports/checkpoints remain in Git. No course
  specification requiring permanent per-job audit history was found in the
  repository; if such a requirement exists this decision must be revisited.
- **TTL mismatch: fixed.** Claims start at submission and results at completion;
  with the current equal TTLs the claim expires first. GET/SSE now consult
  the result backend when a claim is absent. Resubmitting a guide with a
  retained completed result reuses it instead of dispatching another task.
  Once both records expire, status is 404 and a new submission can run it.
  PENDING plus a live claim remains queued: Celery PENDING alone cannot prove
  a lost result and must not trigger deletion of legitimate queued work.
- **Runtime dependency lock: implemented.** `requirements-runtime.lock` locks
  transitive dependencies with SHA256 hashes for Python 3.11. Docker builds
  and CachyOS runtime setup install it with `--require-hashes`. Test/ML extras
  remain separate; they are not fully transitively locked.
- **Engine duplicate guard: implemented.** Sorted hits pass through
  `std::unique`; native validation explicitly checks duplicate coordinates.
- **ONNX artifacts: keep them committed.** A clean checkout must work without
  retraining. Keep the exported graph, external weights and provenance together;
  changing the served model requires re-export verification and a scoring
  version bump. The strict checkpoint is research evidence, not automatically
  the graph currently served by the worker.
- **Scope decisions:** bulges/non-NGG PAMs and a larger independent dataset are
  future research work. GCC builder upgrade and host Redis overcommit tuning
  remain requirements for production deployment, not prototype blockers.

### Validation of Yakup's changes

70 API/scoring/result-contract tests pass, including claim-only expiry,
retained-result reuse, and full-expiry/resubmission. Native rebuild and toy
validation pass at mismatch limits 3 and 4, including 20 repeated scans with
0 MB RSS drift and no duplicate coordinates.

### What remains

The merged images built successfully using the hash-pinned runtime lock.
Live API → Redis → Celery → native engine → ONNX acceptance passed with five
toy hits, scoring version 4 and declared contigs `toy1,toy2`. Test job:
`ca97a60d8afbb9cac65146fcca47d077`. Removing its claim preserved GET/SSE
access and cached resubmission; expiring its result returned 404 and allowed
a fresh successful scan. Temporary containers were stopped; original reference
volumes were preserved. Runtime locked installation passed `pip check`.

The agreed chr22 prototype implementation and acceptance checks are complete.
This Round 2 work is prepared for publication on `yakup`; the Git commit and
remote branch record its publication status. No implementation steps remain
within the documented prototype scope. Formal course submission and any
supervisor-specific acceptance requirements are separate from code completion.
No PostgreSQL implementation, new dataset collection or whole-GRCh38 indexing
is needed to finish the agreed chr22 prototype. Those are scope expansions.
An immutable archive of the original index/model/software would be needed to
reproduce historical results after configurations are replaced; cache IDs alone
do not provide that archive.
