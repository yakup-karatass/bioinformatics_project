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
├── requirements.txt                # Pinned Python dependencies for API, worker, build, and tests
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
│       ├── config.py               # Settings (Redis URLs, task queues, TTL)
│       ├── schemas.py              # Pydantic v2 validation (GrnaQuery [0-4 mm], JobStatus)
│       └── routers/
│           └── grna.py             # 202 Accepted, SHA256 deduplication, SSE streaming
├── worker/                         # Celery Execution Layer
│   ├── Dockerfile                  # Multi-stage Docker build (builds C++ engine -> worker)
│   ├── celery_app.py               # Worker setup, @worker_ready index preloading
│   └── tasks.py                    # `crispr.search_offtargets` task definition
└── scripts/                        # Development & Verification Scripts
    ├── prepare_fasta.py            # Generates synthetic toy.fa or downloads hg38 Chr22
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
  - **Idempotency & Coalescing:** Computes SHA-256 hash of `query + max_mismatch`. Uses Redis `SET NX` locks to ensure concurrent identical requests do not duplicate backend worker tasks.
  - **Non-blocking Event Loop:** Wraps synchronous Celery dispatch and Redis calls with `run_in_threadpool`.
  - **Push Notifications:** Provides an SSE endpoint `/api/v1/grna/jobs/{job_id}/events` for live progress updates.
- **Celery Worker (`worker/`):**
  - Configured with `--pool=threads` so worker threads share a single loaded memory instance of the multi-gigabyte FM-index.
  - Uses `@worker_ready.connect` signal to eagerly warm up the index at container boot, avoiding first-query latency.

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

## 5. Next Steps for Upcoming Sprints
1. **Scoring Algorithms:** MIT single-site and aggregate guide-specificity scoring are implemented in `worker/scoring.py` and attached to worker results. Add CFD (Cutting Frequency Determination) next, using a reviewed, versioned mismatch/PAM lookup table.
2. **Batch Ingestion:** Test and benchmark large guide batches (`POST /api/v1/grna/search/batch`).
3. **Persistent Result Storage:** Transition completed jobs from Redis TTL expiration to PostgreSQL / MinIO for audit trails and result persistence.
