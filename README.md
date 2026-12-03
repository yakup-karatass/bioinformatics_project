# CRISPR-Cas9 gRNA Off-Target Search Engine

This project is an asynchronous prototype for finding SpCas9 (NGG PAM)
off-targets with up to four substitutions. A client sends a 20-nt guide to the
API; FastAPI queues the work; Celery runs the scan; and a C++/SeqAn3 engine
searches a prebuilt genome index in worker memory.

```text
Client -> FastAPI -> Redis -> Celery worker -> C++/SeqAn3 index -> scored result
```

The completed result contains genomic coordinates, strand, PAM, mismatch
count, per-site MIT and CFD scores, an optional ONNX model score and attention,
and aggregate MIT guide specificity. These are research-ranking outputs, not
clinical advice.

## Current project status

Both halves of the project are in place. Yakup's engine, API orchestration,
Docker workflow, MIT scoring and toy validation; Büşra's CFD scoring, trained
model, gene-to-guides design endpoint and web interface. The tool now takes a
gene symbol and returns candidate guides ranked by a genome scan.

Read these documents before making changes:

- [Current project report 2](CURRENT_PROJECT_REPORT2.md): the current state of
  the whole project, what each component does, and what is verified.
- [Scoring and machine learning report](ML_PIPELINE_REPORT.md): CFD
  verification, the model, chromatin accessibility, and what the evaluation
  does and does not establish.
- [Yakup handover](HANDOVER_YAKUP.md): what changed in the backend, the
  updated result contract, and open work.
- [Current project report](CURRENT_PROJECT_REPORT.md) and
  [Büşra handover](HANDOVER_BUSRA.md): the state at the first handover. Still
  accurate about the engine and the operational details; superseded on
  scoring.
- [Project summary](PROJECT_SUMMARY.md): detailed design decisions and native
  engine background.
- [Yakup reliability report](YAKUP_RELIABILITY_REPORT.md): dependency audit,
  backend fixes, checks performed, and remaining acceptance work.

## Requirements

- CachyOS/Arch Linux for the supplied setup script.
- Internet access for first-time package and source downloads.
- `sudo` access for system packages and Docker service setup.
- About 16 GB RAM for the toy/chr22 workflows. Do **not** attempt full GRCh38
  indexing on a 16 GB computer; it needs more than 100 GB peak RAM.

Production API/worker, native-build, and security-audit Python dependencies are
exact pins in the root [`requirements.txt`](requirements.txt). Optional test
dependencies are in `requirements-dev.txt`. The model training and analysis
scripts use the separately pinned `requirements-ml.txt` so PyTorch, pandas,
SciPy, scikit-learn and pyBigWig do not inflate production images. Run the ML
pipeline in a Python 3.11 environment:

```bash
python3.11 -m venv .venv-ml
.venv-ml/bin/python -m pip install -r requirements-ml.txt
```

## First-time CachyOS setup

From the repository root, run:

```bash
bash scripts/setup_cachyos.sh
```

The script installs CMake, pip, Docker, Docker Compose, compiler tools, and
compression libraries; loads Docker networking modules; creates a project-local
Python 3.11 environment; installs pinned dependencies; downloads SeqAn3 v3.3.0;
builds the engine; and runs native plus Python tests.

If the script reports a newer installed kernel, reboot first, then run it again:

```bash
sudo reboot
```

After setup, open a new terminal or activate the Docker group in the current
one:

```bash
newgrp docker
docker version
```

`docker version` must show both a **Client** and a **Server** section.

## Windows setup (Büşra)

The recommended Windows environment is **WSL2 + Docker Desktop**. The native
SeqAn3 engine is developed and tested with a Linux C++ toolchain; do not try to
build it with Visual Studio/MSVC. WSL2 provides the same Bash/Docker workflow
used by this README.

### 1. Install WSL2 and Docker Desktop

Open **PowerShell as Administrator** and install Ubuntu if WSL2 is not already
available:

```powershell
wsl --install -d Ubuntu
```

Restart Windows if prompted, then complete Ubuntu's first-run username and
password setup. Install Docker Desktop for Windows and, in Docker Desktop:

1. Enable **Use the WSL 2 based engine**.
2. Open **Settings -> Resources -> WSL Integration**.
3. Enable integration for the Ubuntu distribution used for this project.
4. Apply changes and wait for Docker Desktop to finish starting.

### 2. Put the repository in the WSL Linux filesystem

Open the Ubuntu/WSL terminal and clone or copy the repository under your Linux
home directory. This is faster and avoids Windows-file-permission issues:

```bash
cd ~
git clone <repository-url> bioinformatics_project
cd ~/bioinformatics_project
```

If the repository was supplied as a folder rather than a Git URL, copy it into
`~/bioinformatics_project` from WSL. Avoid running builds directly under
`/mnt/c/...` when possible.

Verify Docker Desktop is accessible inside WSL:

```bash
docker version
```

It must show both **Client** and **Server** sections. If it only shows Client,
start Docker Desktop and re-check WSL Integration settings.

### 3. Run the Docker toy workflow in WSL

The CachyOS setup script uses Pacman and should **not** be run in Ubuntu/WSL.
For Büşra's Docker-based development workflow, create the synthetic FASTA,
then use the standard Docker commands:

```bash
python3 scripts/prepare_fasta.py toy
docker compose build
FASTA_NAME=toy.fa docker compose --profile tools run --rm index-builder
CRISPR_ASSEMBLY=toy CRISPR_INDEX_ID=toy-v1 docker compose up -d --force-recreate redis api worker
docker compose ps
```

Open `http://localhost:8000/healthz` in a Windows browser, or test from WSL:

```bash
curl -s http://localhost:8000/healthz
curl -i http://localhost:8000/readyz
```

`/healthz` confirms that the API process is running. `/readyz` also checks
Redis and returns HTTP 503 if the API cannot accept and track jobs. Continue
with the search-job commands in [Submit and retrieve a search job](#submit-and-retrieve-a-search-job).

### 4. Optional: native engine development in WSL

Docker is enough to run the project. Only install native build tools if Büşra
will change C++ engine code or run the standalone native test:

```bash
sudo apt update
sudo apt install -y build-essential cmake git python3-venv python3-pip zlib1g-dev libbz2-dev
python3 -m venv .setup-venv
.setup-venv/bin/python -m pip install --upgrade pip uv
.setup-venv/bin/uv venv --clear --seed .venv --python 3.11
.venv/bin/python -m pip install -r requirements.txt
mkdir -p .deps
git clone --recurse-submodules --depth 1 --branch 3.3.0 https://github.com/seqan/seqan3.git .deps/seqan3
PATH="$PWD/.venv/bin:$PATH" cmake -S engine -B build -DCMAKE_BUILD_TYPE=Release \
  -Dseqan3_DIR="$PWD/.deps/seqan3/build_system" \
  -Dpybind11_DIR="$(.venv/bin/python -m pybind11 --cmakedir)" \
  -DPYTHON_EXECUTABLE="$PWD/.venv/bin/python"
cmake --build build -j"$(nproc)"
.venv/bin/python scripts/test_engine.py --module-dir build --fasta data/fasta/toy.fa --rebuild
```

### PowerShell Docker-only equivalents

If Büşra runs Docker Compose from PowerShell rather than WSL, environment
variables use this syntax. The repository must still contain `data/fasta/toy.fa`:

```powershell
$env:FASTA_NAME = "toy.fa"
docker compose --profile tools run --rm index-builder
$env:CRISPR_ASSEMBLY = "toy"
$env:CRISPR_INDEX_ID = "toy-v1"
docker compose up -d --force-recreate redis api worker
```

Use WSL for `scripts/setup_cachyos.sh`, native C++ compilation, and other Bash
commands. PowerShell is suitable for Docker commands only.

## Validate the native engine without Docker

The setup script runs these checks automatically. Run them again after changing
C++ search code, scoring code, or the toy generator:

```bash
.venv/bin/python scripts/prepare_fasta.py toy
.venv/bin/python scripts/test_engine.py --module-dir build --fasta data/fasta/toy.fa --rebuild
.venv/bin/python -m unittest discover -s tests -v
```

Expected native result: `ALL OK`. The toy test validates forward and reverse
strands, NGG PAM filtering, 0--4 mismatches, invalid input rejection, and
repeated-search memory stability.

## Start the full stack with the toy genome

Run every command from the repository root in a terminal where `docker version`
works.

### 1. Build images

```bash
docker compose build
```

Re-run this command whenever a Dockerfile or `requirements.txt` changes. To
rebuild only the API after changing dependencies:

```bash
docker compose build api
docker compose up -d --force-recreate api
```

### 2. Build the toy genome index

The setup script creates `data/fasta/toy.fa`. If absent, create it with
`.venv/bin/python scripts/prepare_fasta.py toy`.

```bash
FASTA_NAME=toy.fa docker compose --profile tools run --rm index-builder
```

Expected final message:

```text
index written to /data/index
```

The index is stored in Docker's `genome_index` volume, not in Git.

### 3. Start Redis, API, and worker

```bash
CRISPR_ASSEMBLY=toy CRISPR_INDEX_ID=toy-v1 docker compose up -d --force-recreate redis api worker
docker compose ps
```

`CRISPR_ASSEMBLY=toy` makes result metadata truthful for the synthetic index.
For a real GRCh38-based index, use `CRISPR_ASSEMBLY=GRCh38` or omit the variable
because `GRCh38` is the default.

Expected service state:

- `redis`: `healthy`
- `api`: `Up`, listening on port `8000`
- `worker`: `Up`

Inspect startup logs if a service is not healthy:

```bash
docker compose logs --tail=100 worker
docker compose logs --tail=100 api
```

The worker log should contain `celery@... ready.` and no index-load exception.

## Submit and retrieve a search job

Confirm API health:

```bash
curl -s http://localhost:8000/healthz
```

Expected response:

```json
{"status":"ok"}
```

Submit a toy search with a four-mismatch limit:

```bash
curl -s -X POST http://localhost:8000/api/v1/grna/search \
  -H "Content-Type: application/json" \
  -d '{"query":"GAGTCCGAGCAGAAGAAGAA","max_mismatch":4}'
```

The response contains `job_id` and `status_url`. Retrieve the finished result
by replacing `<job_id>`:

```bash
curl -s http://localhost:8000/api/v1/grna/jobs/<job_id>
```

For the toy request above, a successful result has:

```json
{
  "status": "DONE",
  "result": {
    "assembly": "toy",
    "n_hits": 5,
    "hits_by_mismatch": {"0": 2, "1": 0, "2": 1, "3": 1, "4": 1}
  }
}
```

The result also contains `mit_score` on every hit and
`scoring.mit_guide_specificity`. Exact hits score 100 but are excluded from the
aggregate off-target-risk calculation.

## Run against hg38 chromosome 22

Use chromosome 22 for a realistic local validation target. It is much smaller
than full GRCh38 but still represents genuine reference data.

```bash
.venv/bin/python scripts/prepare_fasta.py chr22
FASTA_NAME=chr22.fa docker compose --profile tools run --rm index-builder
CRISPR_ASSEMBLY=GRCh38 CRISPR_INDEX_ID=chr22-v1 docker compose up -d --force-recreate api worker
```

Redis can remain running. Recreate API and worker together so both use the new
cache namespace. Use the same API commands shown above after they restart.
`CRISPR_ASSEMBLY` controls result metadata; `CRISPR_INDEX_ID` separates cache
entries; building the index volume is what actually selects the searched
reference.

## Scores and output fields

| Field | Meaning |
| --- | --- |
| `chrom`, `start`, `end` | Contig and 0-based half-open target coordinate. |
| `strand` | `+` or `-` guide strand. |
| `target` | 20-nt candidate in guide 5'->3' orientation. |
| `pam` | PAM in guide orientation; accepted sites are NGG-compatible. |
| `mismatches` | Hamming distance from query guide, 0--4. |
| `alignment` | A pipe character per matching base, `X` per mismatch, in guide orientation. |
| `mit_score` | MIT/Hsu predicted relative single-site cleavage activity, 0--100; higher means greater predicted risk. |
| `cfd_score` | CFD (Doench et al. 2016), 0--1. Weights each mismatch by the RNA:DNA pair as well as its position. |
| `model_score` | CNN-BiLSTM trained on CRISPR-Bulge, 0--1. Absent when the model did not load. |
| `attention` | 20 weights, one per spacer position, showing what the model used for this site. Absent with `model_score`. |
| `mit_guide_specificity` | Aggregate 0--100 guide specificity; higher means more specific. |

| `index_id` | The configured label of the index that was searched. |
| `searched_contigs` | Contigs the index covers, or `null` if undeclared. A guide is only clean where the index looked. |

The response also carries `scoring.models` (which scorers ran),
`scoring.scoring_version`, `scoring.cfd_table_version` and
`scoring.model_available`. The third scorer is labelled `(this project)`
because MIT and CFD are published, independently validated methods and it is
not.

All three rank off-target risk and none is a clinical safety verdict. On the
GUIDE-seq test set CFD and the model each beat MIT on AUROC; the two cannot be
told apart from each other. The intervals are in
[ML_PIPELINE_REPORT.md](ML_PIPELINE_REPORT.md).

## Design guides for a gene

Searching requires a 20-nt guide, which assumes one has already been chosen.
`POST /api/v1/grna/design` starts from a gene symbol instead:

```bash
curl -s -X POST http://localhost:8000/api/v1/grna/design \
  -H "Content-Type: application/json" \
  -d '{"gene":"HBB"}'
```

It resolves the symbol through Ensembl, takes the MANE Select transcript, and
returns every NGG-PAM 20-mer in its exons with GC content, position along the
transcript, a rule-based filter score and warnings. HBB returns 121
candidates.

The rule-based score is a sequence filter, not an efficiency model, and says
nothing about where else in the genome a guide binds. That is what the scan
is for.

If Ensembl cannot be reached, the same lookup is done through UCSC and the
response field `source` says which service answered. To exercise that path
directly:

```bash
python3 api/app/guide_design.py HBB --source UCSC --limit 5
python3 api/app/guide_design.py HBB --source Ensembl --limit 5
```

Both print the same locus and the same candidates.

## Web interface

With the stack running, open:

```text
http://localhost:8000
```

One page, served by the API itself: enter a gene, review the candidates, click
one to mark its cut site in the genome browser and scan it for off-targets.
The browser zooms from the whole locus down to single bases, where the query
is drawn under the reference with the differing nucleotides highlighted.
`Scan top N` scans the shortlist through the batch endpoint and re-ranks the
table by measured MIT specificity, adding off-target count, worst CFD and
worst model score per guide. Every column sorts, the off-target table exports
as CSV, and three panels show how far the matches sit from the guide, where
they fall across the chromosomes, and which spacer positions the model
weighted. Each chart has a table view beside it, and the icon in the header
switches between the dark and light themes.

A sequence explorer draws the selected guide as a base-paired duplex or as a
double helix, with the PAM, the PAM-proximal seed and the cut site marked, and
translates the protospacer in any of its three reading frames. Selecting a
base, rung, codon or attention bar focuses that position in every panel at
once and reports what the scan found there. Below it, any off-target site can
be aligned against the guide column by column, with the substitutions crossed
and the seed ones counted separately.

The interface is five files in `api/app/static`: `index.html` for the markup,
`app.css` for the styles and the two themes, `app.js` for the logic and
charts, `viz.js` for the interactive sequence views, and `browser.js` for the
genome browser. The directory is mounted into the API container, so editing
any of them needs only a page refresh. They are also copied into the image, so
a built image is self-contained.

## Stop or reset services

Stop containers while keeping the Redis and genome-index volumes:

```bash
docker compose down
```

Start them again later (the index remains available):

```bash
CRISPR_ASSEMBLY=toy docker compose up -d redis api worker
```

To delete **all** local Docker data, including the genome index and cached job
results, run the following command. You must rebuild the index afterward:

```bash
docker compose down -v
```

### Keep the normal genome-index volume safe during acceptance tests

For a repeat toy test when the default project may contain chr22 or another
reference, use a separate Compose project name. It creates separate containers
and volumes. On a fresh run:

```bash
docker compose -p yakup_acceptance build
FASTA_NAME=toy.fa docker compose -p yakup_acceptance --profile tools run --rm index-builder
CRISPR_ASSEMBLY=toy CRISPR_INDEX_ID=toy-v1 docker compose -p yakup_acceptance up -d redis api worker
```

Run the same POST and status GET commands above. The isolated acceptance
volumes persist when stopped with:

```bash
docker compose -p yakup_acceptance down
```

To start the already-built test stack again, run the `up -d` command without
rebuilding its index.

## Run the tests

51 tests cover scoring, API job lifecycle, cache identity, readiness and SSE
timeout behavior. They need no Redis and no broker -- `fakeredis` and a
recording Celery stub stand in -- and finish in about a quarter of a second.

```bash
python3 -m venv .venv-test
.venv-test/bin/pip install -r requirements-dev.txt
.venv-test/bin/pytest tests/ -q
```

Install `requirements-dev.txt` **on its own**, not together with
`requirements.txt`. The test client uses `httpx2`, required by the pinned
Starlette version. The runtime file pins `onnxruntime` and `numpy` for the
worker's Python 3.11 image, and those pins have no wheels on some newer host
interpreters. The tests need neither.

The optional machine-learning analysis dependencies are listed separately in
`requirements-ml.txt`; that environment is for rebuilding the training and
analysis pipeline, not for running the API/worker service.

## Development checklist

Before starting a new feature:

1. Read [CURRENT_PROJECT_REPORT2.md](CURRENT_PROJECT_REPORT2.md) and the
   handover for the half of the project you are touching.
2. Run `.venv-test/bin/pytest tests/ -q`; it needs nothing started.
3. Run the native test suite after changing engine or scoring code.
4. Rebuild affected Docker images after changing code or dependencies.
   Editing the page alone needs no rebuild.
5. Confirm a toy API job reaches `DONE` before moving to chr22. Set
   `CRISPR_ASSEMBLY` and change `CRISPR_INDEX_ID` whenever reference/index
   contents change, then recreate both API and worker. These values separate
   cached jobs but do not build or select the index volume.
6. After retraining, re-export the model with `ml/export_onnx.py` and rebuild
   the worker.
7. Keep large FASTA files, built indexes, local environments, and secrets out
   of Git; `.gitignore` and `.dockerignore` already enforce this.

## Runtime dependency lock and temporary job history

Docker and the CachyOS setup script install `requirements-runtime.lock` with
hash verification on Python 3.11. To update it after editing `requirements.txt`:

```bash
python3.11 -m venv .venv-lock
.venv-lock/bin/python -m pip install pip-tools==7.7.0
.venv-lock/bin/pip-compile --generate-hashes --output-file=requirements-runtime.lock requirements.txt
```

Review the lockfile diff and rebuild API and worker. The runtime lock does not
lock the optional test/ML stacks or OS packages/base image tags.

The prototype keeps job results temporarily in Redis (24 hours from task
completion). Status and SSE can recover a retained result after its submission
claim expires; resubmission then uses the result cache. When both records are
expired the status endpoint returns 404; submit the guide again to recompute.
Export results before expiry if a permanent record is needed. Historical exact
reproduction requires retaining the original reference, model and software too.
