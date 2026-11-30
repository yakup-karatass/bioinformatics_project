# Project Overview & Handoff Summary: CRISPR-Cas9 gRNA Off-Target Search Engine

**Platform:** Enterprise-Grade CRISPR-Cas9 gRNA Design & Off-Target Risk Prediction  
**Current Milestone:** Sprint 2 (Local Prototype & HPC Algorithm Validation)  
**Target Environment Migration:** Arch Linux-based (CachyOS) for optimized HPC execution (native GCC 13/14, AVX-512/x86-64-v3/v4 support).

---

## 1. Architecture Overview

The system is decoupled into three distinct architectural layers to avoid blocking web traffic on computationally heavy genome scans:

```
[ Client / Frontend ]
          │ (REST / SSE)
          ▼
   [ FastAPI API ] (Async Orchestrator)
     ├── Redis (DB 2: De-duplication, state cache, SSE events)
     └── run_in_threadpool -> Celery Publisher
          │ (Redis DB 0: Broker)
          ▼
   [ Celery Worker Pool ] (HPC Worker Layer)
     ├── Single process index residency (load_index at boot)
     ├── Thread-pool concurrency (--pool=threads, shares RAM)
     └── pybind11 C++ Module (`crispr_engine`)
          │
          ▼
   [ SeqAn3 C++ Core ]
     ├── Bidirectional FM-Index (`seqan3::bi_fm_index`)
     ├── Packed Contig Genome Storage (`genome.bin`)
     └── Forward/Reverse Search + NGG PAM Verification
```

---

## 2. Directory Structure & File Manifest

```
bioinformatics_project/
├── docker-compose.yml              # Multi-container orchestration (API, Worker, Redis, Index-Builder)
├── requirements.txt                # Pinned API/worker runtime, native build, and audit dependencies
├── requirements-dev.txt            # Isolated API/scoring test dependencies
├── requirements-ml.txt             # Optional training/analysis stack
├── .gitignore                      # Excludes large binaries, indexes, and fasta files
├── engine/                         # HPC C++ Core Engine & pybind11 Module
│   ├── CMakeLists.txt              # C++20 build definition (finds SeqAn3 & pybind11)
│   ├── include/
│   │   └── crispr/
│   │       └── engine.hpp          # Public API: Engine class, OffTargetHit struct
│   └── src/
│       ├── engine.cpp              # Core bidirectional FM-Index search & PAM filtering
│       ├── bindings.cpp            # pybind11 bindings (GIL release, build/load/search)
│       └── build_index.cpp         # Standalone CLI binary for building index on server/VM
├── api/                            # FastAPI Asynchronous Web Service
│   ├── Dockerfile                  # Slim Python 3.11 container
│   └── app/
│       ├── main.py                 # Lifespan context manager, Redis pool, Celery init
│       ├── config.py               # Settings (Redis URLs, queues, TTL, cache namespace)
│       ├── schemas.py              # Pydantic v2 validation (GrnaQuery [0-4 mm], JobStatus)
│       ├── guide_design.py         # Gene symbol -> candidate guides (Ensembl, UCSC fallback)
│       ├── routers/
│       │   ├── grna.py             # 202 Accepted, SHA256 deduplication, SSE streaming
│       │   └── design.py           # POST /design: gene symbol to ranked candidates
│       └── static/
│           └── index.html          # Single-page UI: IGV.js, batch scan, risk map, CSV
├── worker/                         # Celery Execution Layer
│   ├── Dockerfile                  # Multi-stage Docker build (builds C++ engine -> worker)
│   ├── celery_app.py               # Worker setup, @worker_ready index + model preloading
│   ├── tasks.py                    # `crispr.search_offtargets` task definition
│   ├── scoring.py                  # MIT and CFD per hit, aggregate guide specificity
│   ├── cfd_table.json              # Versioned CFD weights (nbt.3437-CFD), not approximated
│   ├── encoding.py                 # The one 20x16 encoder, shared by training and serving
│   ├── model_runtime.py            # ONNX session, lazy load, degrades to MIT/CFD on failure
│   └── offtarget.onnx(+.data,.json) # Exported model graph, weights and provenance
├── ml/                             # Training & Analysis (not in production images)
│   ├── inspect_data.py             # CRISPR-Bulge dataset composition
│   ├── reachability.py             # What fraction of positives the engine can reach
│   ├── prepare_data.py             # Reachable subset -> 20x16 encoded .npz splits
│   ├── model.py                    # CNN-BiLSTM with additive attention (68,929 params)
│   ├── train_model.py              # Training, evaluation, --shuffle-labels control
│   ├── encode_setup.py             # ENCODE ATAC-seq track discovery and download
│   ├── add_accessibility.py        # Chromatin accessibility join and evaluation
│   ├── compare_scorers.py          # Guide-resampled confidence intervals and agreement
│   ├── export_onnx.py              # Checkpoint -> ONNX, verified against PyTorch
│   └── models/                     # Checkpoints and result JSON (data/ and encode/ are not)
├── tests/                          # 51 tests, no services required
│   ├── conftest.py                 # fakeredis + recording Celery stub fixtures
│   ├── test_scoring.py             # MIT/CFD formulas and validation
│   └── test_api_jobs.py            # Job lifecycle: dedup, retry, status, SSE, readiness
└── scripts/                        # Development & Verification Scripts
    ├── prepare_fasta.py            # Generates synthetic toy.fa or downloads hg38 Chr22
    ├── setup_cachyos.sh            # One-shot CachyOS bootstrap, build and validation
    └── test_engine.py              # Standalone Python test script for debugging .so & memory leaks
```

---

## 3. What Was Completed & Key Decisions

### A. C++ SeqAn3 Engine (`engine/`)
- **Index Strategy:** Uses a bidirectional FM-index (`seqan3::bi_fm_index`) on `seqan3::dna5`. A bidirectional index enables bi-directional pruning schemes essential for search with 0–4 mismatches.
- **PAM Verification on Both Strands:**
  - Guides are 20 bp.
  - Forward strand (`+`): Verifies `NGG` at `p + 20` to `p + 22` directly against the reference.
  - Reverse strand (`-`): Query is reverse-complemented; on the reference forward sequence, the PAM corresponds to `CCN` at positions `p - 3` to `p - 1`.
  - The engine outputs all coordinates and PAM representations in standard 5'→3' guide orientation.
- **SeqAn3 Compatibility Workaround:** Avoided fragile `ranges::to` / `views::to` standard library incompatibilities by implementing lightweight zero-overhead loops and explicit transforms.
- **Index Serialization:** Builds `index.fm` via Cereal archives and `genome.bin` containing contig metadata and raw genomic strings for verification.
- **Mismatch Tolerance:** Configured to support up to 4 mismatches (`hard_max_mismatch = 4`).

### B. Python Bindings (`engine/src/bindings.cpp`)
- Exposes three high-level methods:
  - `build_index(fasta_path, out_dir)`: Releases GIL, builds binary index.
  - `load_index(index_dir)`: Releases GIL, loads the index into a thread-safe singleton.
  - `search_offtargets(query, max_mismatch)`: Releases GIL during genomic search, translates hits into Python dictionary coordinates `(chrom, start, end, strand, mismatches, target, pam)`.

### C. Hardware Constraints & Memory Safeguards (16 GB Local RAM)
- Indexing the complete human genome (GRCh38, ~3.1 Gb) requires **100+ GB of peak RAM** during Suffix Array construction.
- Created `scripts/prepare_fasta.py`:
  - `python scripts/prepare_fasta.py toy`: Creates a 4 MB mock genome with pre-planted off-target sites, decoy PAMs, and ground truth (`toy.truth.json`).
  - `python scripts/prepare_fasta.py chr22`: Downloads human chromosome 22 (~51 MB), enabling real-world human genomic validation within ~1–2 GB RAM.
- `docker-compose.yml` uses an environment-driven limit `WORKER_MEM_LIMIT:-4g` and configurable `FASTA_NAME`.

### D. Microservice & Orchestration Layer
- **FastAPI Router (`api/app/routers/grna.py`):**
  - **Idempotency & Coalescing:** Computes SHA-256 from the guide, mismatch limit, assembly label, index ID, and scoring version. Uses Redis `SET NX` locks to coalesce identical work within that namespace.
  - **Non-blocking Event Loop:** Wraps synchronous Celery dispatch and Redis calls with `run_in_threadpool`.
  - **Health and updates:** `/healthz` reports liveness, `/readyz` checks Redis readiness, and the bounded SSE endpoint `/api/v1/grna/jobs/{job_id}/events` emits status updates and keep-alives.
- **Celery Worker (`worker/`):**
  - Configured with `--pool=threads` so worker threads share a single loaded memory instance of the multi-gigabyte FM-index.
  - Uses `@worker_ready.connect` signal to eagerly warm up the index at container boot, avoiding first-query latency.

### E. Scoring Layer (`worker/scoring.py`, `worker/cfd_table.json`)
- **MIT (Hsu et al. 2013)** verified against CRISPOR's `calcHitScore` on 20,000 random targets; maximum deviation 5e-5.
- **CFD (Doench et al. 2016)** added from the reference lookup table in `crisporWebsite/CFD_Scoring` (240 mismatch weights, 16 PAM weights) rather than approximated. Verified against a port of `cfd-score-calculator.py` on 50,000 random triples; maximum deviation 5e-7. The table is a versioned data file so the response can state which one produced a score.
- Each hit also carries an `alignment` string, and the response records `scoring_version` and `cfd_table_version`.

### F. Off-Target Model (`ml/`, `worker/model_runtime.py`)
- **Architecture:** two 1D convolutions, a bidirectional LSTM and additive attention over the 20 spacer positions; 68,929 parameters, deliberately small for a 27k-row training set.
- **Data:** the reachable subset of the CRISPR-Bulge release -- bulges, >4 substitutions and non-NGG PAMs removed so training and production share one distribution. Train/validation split by sgRNA, tested on a different assay (GUIDE-seq).
- **Serving:** exported to ONNX and run under onnxruntime, roughly 50 MB against about 2 GB for torch in an image that is rebuilt constantly. The export verifies itself against PyTorch and refuses to write a graph that disagrees. A missing or inconsistent graph degrades to MIT and CFD rather than failing the scan.
- **Evidence and its limits:** evaluated twice -- once on the split where all 58 test guides also appear in training under the other assay, and once with them withheld from training. The model beats MIT on AUROC on both (+0.0741 strict, interval excluding zero). It does not beat CFD on either; the apparent parity with CFD on AUPRC was the overlap, and withholding the guides drops the model to MIT's level (0.3733 against 0.3735). Attention recovers the seed region unsupervised in both (r = 0.892 and r = 0.471). Full numbers in `ML_PIPELINE_REPORT.md`.
- **Chromatin accessibility** is associated with cellular off-target activity (1.26x, p = 3.1e-09, with an in-vitro null control) but did not improve ranking under any combination tested. Documented, not shipped.

### G. Gene-to-Guides and Interface (`api/app/guide_design.py`, `api/app/static/index.html`)
- **`POST /api/v1/grna/design`** resolves a gene symbol through the Ensembl REST API, takes the MANE Select transcript, and returns every NGG-PAM 20-mer in its exons with GC content, position along the transcript, a rule-based filter score and warnings. HBB returns 121 candidates. UCSC is a fallback when Ensembl cannot be reached, and the response names the source that answered.
- **Single page served by the API itself** (no build step): candidate table, IGV.js browser, per-site off-target table with all three scores, CSV export.
- **Batch scan** submits the shortlist through the existing batch endpoint and re-ranks the table by measured MIT specificity; every column sorts, because the three scorers disagree about which guide is risky.
- **The page states what it does not know.** Unscanned and failed guides read as unknown rather than zero off-targets; the chromosome map fades contigs absent from the index so blank lanes are not mistaken for clean ones; the attention caption is generated from the result rather than asserting a fixed shape.

---

## 4. Setup Guide for CachyOS (Arch Linux)

CachyOS is optimized for performance (custom Linux kernel, compiler flags for x86-64-v3/v4). Follow these steps after completing your OS switch:

### Step 1: Install System Dependencies
```bash
sudo pacman -Syu
sudo pacman -S base-devel git cmake gcc clang python python-pip redis docker docker-compose
# Optional for debugging:
sudo pacman -S gdb valgrind
```

Ensure your user is in the `docker` group:
```bash
sudo systemctl enable --now docker
sudo usermod -aG docker $USER
newgrp docker
```

### Step 2: Local Native Build & Testing (Without Docker)
SeqAn3 requires GCC >= 11/12 or Clang >= 15 with full C++20 support:

```bash
cd ~/bioinformatics_project

# 1. Install pybind11 in your virtual environment
python -m venv .venv
source .venv/bin/activate
pip install pybind11

# 2. Clone SeqAn3 (header-only)
git clone --recurse-submodules --depth 1 --branch 3.3.0 https://github.com/seqan/seqan3.git ~/seqan3

# 3. Configure and compile C++ engine
cmake -S engine -B build -DCMAKE_BUILD_TYPE=Release \
  -Dseqan3_DIR=$HOME/seqan3/build_system \
  -Dpybind11_DIR=$(python -m pybind11 --cmakedir)
cmake --build build -j$(nproc)

# 4. Generate toy genome & run isolated validation test
python scripts/prepare_fasta.py toy
python scripts/test_engine.py --module-dir build --fasta data/fasta/toy.fa --rebuild

# 5. (Optional) Run with Chr22
python scripts/prepare_fasta.py chr22
python scripts/test_engine.py --module-dir build --fasta data/fasta/chr22.fa --index-dir data/index_chr22
```

### Step 3: Run Full Containerized Stack
```bash
# 1. Prepare target FASTA (if not already downloaded)
python scripts/prepare_fasta.py chr22

# 2. Build and run index builder via Docker
FASTA_NAME=chr22.fa docker compose --profile tools run --rm index-builder

# 3. Launch microservices
docker compose up -d redis api worker

# 4. Inspect worker readiness
docker compose logs -f worker
```

### Step 4: Verify Asynchronous API Flow
```bash
# Submit an off-target scan
curl -s -X POST http://localhost:8000/api/v1/grna/search \
  -H "Content-Type: application/json" \
  -d '{"query":"GAGTCCGAGCAGAAGAAGAA","max_mismatch":3}'

# Sample response:
# {"job_id":"a8b3c...","status":"QUEUED","cached":false,"status_url":"http://localhost:8000/api/v1/grna/jobs/a8b3c..."}

# Query job status
curl -s http://localhost:8000/api/v1/grna/jobs/<job_id>
```

---

## 5. Current Status and Remaining Work

The MIT and CFD scorers, trained ONNX model, gene-design endpoint, web
interface, Docker setup, and live toy API-to-worker pipeline are implemented.
The latest live acceptance run returned the expected five toy hits, and all 51
automated tests pass. Details are in `CURRENT_PROJECT_REPORT2.md` and
`YAKUP_RELIABILITY_REPORT.md`.

### Required to close the prototype handover

1. **Büşra's Windows/WSL acceptance:** verify gene design, batch submission,
   status handling and result display against the running backend.
2. **Choose the job-history policy:** either accept and document Redis TTL
   expiration for this prototype, or implement persistent job records and
   test restart/expiry behavior.
3. **Confirm the delivery reference and deployment settings:** record whether
   the deliverable targets toy, chr22 or full GRCh38; review the observed GCC
   and Redis warnings before any production deployment. Full GRCh38 indexing
   needs more than 100 GB peak RAM.
4. **Release closeout:** rerun the test suite after any changes, update the
   handover/report, and sync the completed work to the agreed Yakup branch.

### Highest-impact research work

5. Re-evaluate the model with test guides excluded from training. The current
   GUIDE-seq test guides overlap with CHANGE-seq training, so current model
   comparisons are not a fair unseen-guide evaluation.
6. Expand the independent held-out guide set and update the confidence
   intervals; the current test set contains 58 guides.

### Optional scope expansion

- Add DNA/RNA bulge and non-NGG PAM search only if the project requires that
  broader recall. The current implementation is scoped to SpCas9 NGG and up to
  four substitutions.
- Keep chromatin accessibility as an optional contextual UI layer; current
  analysis found no ranking improvement from adding it.

There is no software state that guarantees “no mistakes.” This checklist is a
bounded acceptance and evidence plan; keep the model and search limitations
visible in reports and UI.

For the live acceptance result, dependency notes and warnings, see
`YAKUP_RELIABILITY_REPORT.md`.
