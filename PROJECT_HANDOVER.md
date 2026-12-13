# Project handover: CRISPR guide design and off-target search

**Audience:** project contributors, reviewers, and AI coding assistants  
**Snapshot:** 2 December 2026; branch `yakup` after commit `5e5ed3b`  
**Status:** research prototype; agreed delivery scope is GRCh38 chromosome 22. The currently launched `yakup_acceptance` stack uses the synthetic toy genome.

## Read this first

The application proposes CRISPR-Cas9 guide sequences from a gene symbol and searches a selected 20-base guide for similar genomic sites with an NGG PAM and up to four substitutions. It reports predicted off-target activity and supports comparing candidate guides in a web page. The system can search **only the contigs present in its built index**. An assembly label is not evidence that the whole assembly was indexed.

Results are research ranking aids, not validated clinical safety decisions. Full GRCh38 indexing is beyond the memory available on the developers' computers (reported peak requirement: over 100 GB); chr22 is the practical human reference for this prototype.

## Contributors and source documents

Yakup's work covers the C++ search/index engine, backend orchestration, Docker workflow, MIT scoring, and reliability. Büşra's work includes CFD scoring, model training and evaluation, gene-to-guide design, the interface, and Windows/WSL acceptance. Both contributed documentation and validation.

- [README.md](README.md): installation, Windows/WSL instructions, commands and user workflow.
- [YAKUP_RELIABILITY_REPORT.md](YAKUP_RELIABILITY_REPORT.md): latest reliability decisions and test evidence; read its Round 2 section first.
- [CURRENT_PROJECT_REPORT2.md](CURRENT_PROJECT_REPORT2.md): integrated project report and scientific scope.
- [ML_PIPELINE_REPORT.md](ML_PIPELINE_REPORT.md): training, scores, evaluation and limitations.
- [HANDOVER_YAKUP.md](HANDOVER_YAKUP.md) and [HANDOVER_BUSRA.md](HANDOVER_BUSRA.md): role-specific history. Later dated additions supersede older outstanding-work lists.

## Architecture and data flow

```mermaid
flowchart LR
  U[Browser UI] -->|gene symbol| D[FastAPI design endpoint]
  D --> E[Ensembl / UCSC]
  U -->|guide and mismatch limit| A[FastAPI search API]
  A --> R[(Redis: claims, queue, results)]
  R --> W[Celery worker]
  W --> C[C++ / SeqAn3 index and genome]
  W --> S[MIT + CFD + ONNX model]
  W --> R
  R --> A
  A --> U
```

1. The browser requests candidate guides by gene symbol. The API queries Ensembl and falls back to UCSC when needed. External annotation sources can differ; the response identifies its source.
2. The user selects a guide or a batch. FastAPI validates inputs, claims a content-addressed job in Redis, and publishes a Celery task.
3. A worker loads the index and model, searches for candidate sites, computes scores and stores the result in Celery's Redis result backend.
4. The page polls job status, displays results and visualizations, and can export a CSV. An SSE endpoint is also available to API clients.

The services are `api`, `redis`, and `worker` in [docker-compose.yml](docker-compose.yml). A one-off `index-builder` creates the index in a Docker volume. The API serves the frontend itself, so there is no separate frontend server.

## Code map

| Path | Purpose |
| --- | --- |
| `api/app/main.py` | FastAPI application, startup, static UI, liveness and readiness. |
| `api/app/routers/design.py`, `api/app/guide_design.py` | Gene lookup and candidate generation, Ensembl/UCSC integration. |
| `api/app/routers/grna.py`, `api/app/schemas.py` | Search submission, batch, status, SSE, validation and job cache. |
| `api/app/static/index.html` | Interface markup: search, tiles, tables, chart and browser cards. |
| `api/app/static/app.css` | Interface styles, the light/dark themes and the validated chart palette. |
| `api/app/static/app.js` | Interface logic: design, scan, sorting, charts, CSV and deep links. |
| `api/app/static/viz.js` | Interactive sequence views: duplex, helix, codon track, alignment and the shared position focus. |
| `api/app/static/browser.js` | The genome browser: tracks, zoom, pan and the base-level reference with the query aligned beneath it. |
| `api/app/static/present.html`, `present.css`, `present.js` | Slide-style presentation page at `/present.html`: idea, pipeline, results, a large letter-by-letter or double-helix comparison, scores and scope. Every number is read live from the API. |
| `engine/src/engine.cpp`, `engine/src/bindings.cpp` | SeqAn3 index search, PAM checks, C++/Python bindings. |
| `engine/src/build_index.cpp` | FASTA-to-index executable. |
| `worker/celery_app.py`, `worker/tasks.py` | Worker initialization, scan task and result assembly. |
| `worker/scoring.py`, `worker/cfd_table.json` | MIT and CFD calculations and versioned CFD weights. |
| `worker/encoding.py`, `worker/model_runtime.py` | Shared model encoding and batched ONNX inference. |
| `worker/offtarget.onnx`, `.onnx.data`, `.onnx.json` | Committed serving model, external weights and provenance. |
| `ml/` | Data preparation, training, model evaluation, accessibility analysis, ONNX export. |
| `tests/`, `scripts/test_engine.py` | Python regression and native toy-ground-truth checks. |
| `requirements.txt`, `requirements-runtime.lock` | Direct runtime dependencies and Python 3.11 hash-pinned runtime resolution. |
| `requirements-dev.txt`, `requirements-ml.txt` | Separate test and optional research/training dependencies. |

## Search and scoring algorithms

### Candidate design

`POST /api/v1/grna/design` resolves a gene, identifies candidate NGG-adjacent 20-mers, and supplies sequence-based filters and warnings. Its design score is a rule-based filter, not a measured editing-efficiency prediction. Exon coordinate conventions are converted at the source adapter boundary: Ensembl is 1-based inclusive; UCSC uses 0-based half-open coordinates. Preserve that conversion when changing sources.

### Genome scan

The index builder reads FASTA and creates `index.fm` plus `genome.bin`. The C++ engine uses a SeqAn3 bidirectional FM-index to search the guide and reverse complement. It verifies the mismatch count and PAM on the reference: NGG after the forward target, corresponding CCN before a reverse-strand target. Windows containing ambiguous `N` are excluded. Duplicate sorted hits are removed. Output target and PAM are expressed in guide 5′→3′ orientation; genomic coordinates are **0-based, half-open**.

The engine searches substitutions only: guide length 20, mismatch limit 0–4, SpCas9 NGG PAM. DNA/RNA bulges and non-NGG PAMs are not supported.

### Scores

| Field | Interpretation |
| --- | --- |
| `mit_score` | Per-site MIT predicted relative activity, 0–100; higher implies more predicted off-target activity. |
| `cfd_score` | Per-site CFD score, 0–1; mismatch identity and position use the committed versioned table. |
| `model_score` | Project CNN-BiLSTM attention model output, 0–1; absent if model inference is unavailable. It is not a calibrated probability for a new dataset. |
| `attention` | 20 model weights, one per guide position, when model output is available. Attention is not proof of causal importance. |
| `mit_guide_specificity` | Aggregate MIT guide specificity, 0–100; higher implies fewer/lower-scoring predicted off-targets. Exact matches are excluded from its off-target risk sum. |

The served model is the committed ONNX export. The separate strict-evaluation checkpoint is research evidence and is not automatically the served model. If ONNX loading or inference fails, the worker serves MIT and CFD and reports `model_available: false`.

In Büşra's stricter evaluation, GUIDE-seq test guides were withheld from training: model AUPRC 0.3733 and AUROC 0.8862; CFD AUPRC 0.4331 and AUROC 0.8709. The model versus CFD difference was not statistically established. The strict split uses only 42 training and 58 test guides, so uncertainty remains substantial. See the ML report for intervals, comparison methods, and the older overlapping split.

## API contract and job lifecycle

Base URL: `http://localhost:8000/api/v1/grna`. Interactive API docs: `http://localhost:8000/docs`.

| Method and path | Purpose |
| --- | --- |
| `POST /design` | Gene symbol to candidate guides. |
| `POST /search` | Submit one validated 20-base guide and mismatch limit; returns HTTP 202 and a job ID. |
| `POST /search/batch` | Submit 1–100 queries. |
| `GET /jobs/{job_id}` | Retrieve `QUEUED`, `RUNNING`, `DONE`, or `FAILED` status and result/error. |
| `GET /jobs/{job_id}/events` | SSE status/results; emits keep-alives and has a configured timeout. |
| `GET /healthz` | API process liveness. |
| `GET /readyz` | API-to-Redis readiness, not a check that the worker or index is ready. |

```bash
curl -sS -X POST http://localhost:8000/api/v1/grna/search \
  -H 'Content-Type: application/json' \
  -d '{"query":"GAGTCCGAGCAGAAGAAGAA","max_mismatch":4}'
# Replace JOB_ID with the returned value:
curl -sS http://localhost:8000/api/v1/grna/jobs/JOB_ID
```

Job IDs hash the normalized guide, mismatch limit, assembly label, index ID and scoring version. Redis database 2 holds API claims, database 0 is the broker and database 1 holds Celery results. Claims expire 24 hours after submission; results expire 24 hours after completion. Polling/SSE can recover a retained result after its claim expires, and resubmission reuses a retained successful result. A missing Celery result can appear as `PENDING`, which is indistinguishable from a queued task while its claim remains. Results are temporary: export them if a lasting record is required. Reproducing a historical result also requires retaining the original reference/index, model and software; the job ID does not archive them.

`CRISPR_ASSEMBLY`, `CRISPR_INDEX_ID`, `CRISPR_INDEX_CONTIGS`, and `CRISPR_SCORING_VERSION` are operator-supplied metadata/cache settings; they do not select or verify the mounted index. Set them consistently for API and worker, use a new index ID whenever index contents change, and bump the scoring version when result shape or scoring changes. The current default scoring version is 4. `searched_contigs` is an operator declaration or `null`, not independently proven index metadata.

## Frontend

For presenting the project, open `http://localhost:8000/present.html`: seven full-screen slides (arrow keys to move, `[` and `]` to change the site, `V` for the helix view, light/dark button in the bar). `?spacer=<20 bases>`, `?slide=N`, `?site=N`, `?view=helix` and `?theme=light` open it pre-set. The working tool is at `http://localhost:8000/`.

Open `http://localhost:8000/`. The page includes gene lookup, candidate guide table and sorting, single and batch scans, a genome browser, an off-target table, a mismatch-tier spectrum, per-position attention, a chromosome risk map and CSV export. It ships a dark and a light theme, following the operating system until the viewer picks one. `?gene=HBB` opens with that design already running and `?spacer=<20 bases>` with that scan already running, which is the easiest way to put the page on a projector.

**Genome browser.** `browser.js` draws it from the project's own data: no external genome service is contacted, and nothing is shown that the API did not return. It sits directly under the gene tiles, full width, with a coordinate ruler, a track-name gutter, and tracks for the gene, the candidate guides, and the sites the scan matched; empty tracks collapse rather than leaving a named blank row. Scroll or the +/- buttons zoom, dragging pans, clicking a guide selects it, and "Whole gene" returns from wherever the view has travelled. Below roughly 0.34 bases per pixel a reference sequence track appears with the **query aligned beneath it and the differing bases highlighted**, which is the view that answers "which nucleotides match". The reference comes from the `windows` the design step now returns; away from the gene -- at an off-target on another contig -- there is no fetched sequence, so the site's own bases as the scan reported them stand in, protospacer and PAM together, and the hint says so. A spacer scanned directly never resolved a gene, so the browser opens on the index's exact match instead. "View" in the off-target table and the site chips in the alignment card both travel the browser to a site.

This replaces IGV.js, which was removed: `igv.createBrowser(el, {genome: "hg38"})` hangs indefinitely here -- it never resolves, never rejects, and logs nothing -- and even when it loads, hg38 coordinates say nothing about a toy index.

**Sequence explorer.** A guide is twenty positions, and the page treats every panel as a view of the same twenty. The selected guide is drawn as a base-paired duplex or as a double helix at the real B-DNA pitch of 10.5 bp per turn, with the PAM, the PAM-proximal seed bracket (positions 11-20) and the blunt cut three bases from the PAM marked on it. A codon track translates the protospacer in any of its three reading frames; those are the frames of the genomic stretch as written, not the gene's transcript frame, and the panel says so. Selecting a base, helix rung, codon or attention bar focuses that position **everywhere at once** - duplex, helix, codon track, alignment view, attention chart and the off-target table's sequence cells - and an inspector reports what the scan found there: how many sites differ at that position and with which substitutions, the worst CFD among them, and the mean model attention. Arrow keys walk the guide; Escape clears.

**Alignment view.** Off-target sites are listed as chips ranked by predicted activity. Choosing one aligns it against the guide column by column, drawing a bond for each pair and crossing the substitutions, and reports how many of them fall inside the seed - the distinction that explains why some four-mismatch sites still score above some two-mismatch ones.

Unscanned and failed items are shown as unknown rather than zero. Contigs outside the declared search scope are drawn as empty outlines in the chromosome map and named in the text beside it. A toy-index result, a guide with more than one perfect match, and an unavailable model are each called out in words above the numbers they affect.

Colour in the charts is assigned by job and not by taste: categorical slot 1 for identity (the on-target site), a single-hue ordinal ramp for the ordered mismatch tiers, and the four reserved status steps for predicted site severity, each printed with its word so no meaning rests on colour alone. Both themes' ramps were checked with the project's palette validator against the surfaces the page actually renders on; re-run it before substituting any of them. Every chart carries a hover and keyboard tooltip plus a table view, so no value is reachable only by pointing at it.

Gene lookup needs internet access for Ensembl, or UCSC as its fallback. The genome browser does not: it draws only what the API returned.

## Start and stop

Docker Engine and Compose must be working (`docker version` must show a server). Existing index volumes can contain valuable data. **Index building overwrites the index in the selected Compose project's volume.** `docker compose down -v` deletes its volumes and data.

For the already prepared isolated toy stack on Yakup's machine:

```bash
CRISPR_ASSEMBLY=toy CRISPR_INDEX_ID=toy-round2 CRISPR_INDEX_CONTIGS=toy1,toy2 \
  docker compose -p yakup_acceptance up -d redis api worker
docker compose -p yakup_acceptance ps
curl -sS http://localhost:8000/readyz
docker compose -p yakup_acceptance logs --tail=50 worker
```

The worker should log that the model loaded and Celery is ready. Stop this stack while preserving its volumes with `docker compose -p yakup_acceptance down`.

For a fresh toy index use a separate Compose project name, create the toy FASTA with `python3 scripts/prepare_fasta.py toy`, build with `docker compose -p yakup_acceptance build`, then run `FASTA_NAME=toy.fa docker compose -p yakup_acceptance --profile tools run --rm index-builder`. This overwrites that project's index volume. Then use the startup command above.

For chr22, first prepare the chr22 FASTA and build the index in a **separately chosen** project/volume. Start API and worker together with `CRISPR_ASSEMBLY=GRCh38`, a unique `CRISPR_INDEX_ID`, and `CRISPR_INDEX_CONTIGS=22`, adjusted to the actual FASTA contig naming. See the README's chr22 and Windows/WSL sections for setup. Never label a toy index as GRCh38 or infer whole-genome coverage from the assembly name.

## Verification and known limits

Previously recorded for Round 2: 70 Python tests passed; the native toy engine test passed for mismatch limits 3 and 4, including duplicate checks and repeated searches; Docker images built with the hashed runtime lock; a live toy API→Redis→Celery→engine→ONNX scan returned five expected hits and passed real claim/result expiry checks. Büşra reported completing the Windows/WSL UI workflow against chr22. These are historical observations, not a guarantee for a later checkout or machine.

To rerun Python tests in an isolated environment:

```bash
python3 -m venv .venv-test
.venv-test/bin/python -m pip install -r requirements-dev.txt
.venv-test/bin/python -m pytest tests/ -q
```

After engine changes, also follow the native toy test instructions in the README. After runtime dependency changes regenerate `requirements-runtime.lock`, review its diff, rebuild images and rerun acceptance. The lock covers Python 3.11 runtime packages and hashes, not every development/ML dependency, OS package or base-image tag.

Known limitations: Redis job history expires; cached job identity depends on correct operator metadata; full-genome indexing needs substantial memory; the model is not calibrated and has limited independent guide data; accessibility was studied but did not improve the evaluated ranking methods; the current engine omits bulges and non-NGG PAMs. The Docker builder's GCC 12.2 warning and Redis host memory-overcommit warning were recorded for production deployment review.

## Remaining project work

The documented chr22 prototype implementation and acceptance checks were reported complete. Confirm the course rubric and submit/review the deliverable; an explicit requirement for permanent per-job audit history would require revisiting the Redis-only choice. Future work can include more independent training/test guides, broader PAM/bulge search, audited historical storage, deployment hardening, and better reference provenance. Those should be treated as new scope unless the project requirements say otherwise.

## Instructions for a future AI contributor

1. Run `git status --short --branch` and read current code and the latest dated report sections before changing anything; preserve uncommitted user work.
2. Verify the running index and metadata before interpreting results. Do not overwrite a volume, clear Redis or run `down -v` without understanding the data impact.
3. Respect the scoring/result contract: change `CRISPR_SCORING_VERSION` consistently in API, worker and Compose when shape or scoring values change, and update contract tests.
4. Keep sequence orientation, chromosome naming, coordinate conventions and model limitations explicit. Do not equate `GRCh38` metadata with full-genome coverage.
5. Use the smallest appropriate test set plus native and live acceptance where engine, index, API/worker integration or dependency changes require it. Report what was actually tested and any gaps.
6. Read the role-specific handovers and git history before merging or pushing; coordinate the `busra` and `yakup` branches according to the user's current request.
