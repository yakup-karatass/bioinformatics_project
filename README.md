# CRISPR-Cas9 gRNA Off-Target Search Engine

This project is an asynchronous prototype for finding SpCas9 (NGG PAM)
off-targets with up to four substitutions. A client sends a 20-nt guide to the
API; FastAPI queues the work; Celery runs the scan; and a C++/SeqAn3 engine
searches a prebuilt genome index in worker memory.

```text
Client -> FastAPI -> Redis -> Celery worker -> C++/SeqAn3 index -> scored result
```

The completed result contains genomic coordinates, strand, PAM, mismatch
count, a per-site MIT score (`mit_score`), and aggregate MIT guide specificity
(`mit_guide_specificity`). These are research-ranking outputs, not clinical
advice.

## Current project status

Yakup's engine, API orchestration, Docker workflow, MIT scoring, and toy
end-to-end validation are complete. Read these documents before making changes:

- [Current project report](CURRENT_PROJECT_REPORT.md): architecture, latest
  validation result, score interpretation, and limits.
- [Büşra handover](HANDOVER_BUSRA.md): completed work, result contract, and
  suggested next sprint tasks.
- [Project summary](PROJECT_SUMMARY.md): detailed design decisions and native
  engine background.

## Requirements

- CachyOS/Arch Linux for the supplied setup script.
- Internet access for first-time package and source downloads.
- `sudo` access for system packages and Docker service setup.
- About 16 GB RAM for the toy/chr22 workflows. Do **not** attempt full GRCh38
  indexing on a 16 GB computer; it needs more than 100 GB peak RAM.

All Python dependencies are exact pins in the single root
[`requirements.txt`](requirements.txt). It includes API/worker runtime,
pybind11 native-build support, testing support, and `pip-audit`.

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
CRISPR_ASSEMBLY=toy docker compose up -d --force-recreate redis api worker
docker compose ps
```

Open `http://localhost:8000/healthz` in a Windows browser, or test from WSL:

```bash
curl -s http://localhost:8000/healthz
```

The expected response is `{"status":"ok"}`. Continue with the search-job
commands in [Submit and retrieve a search job](#submit-and-retrieve-a-search-job).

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
CRISPR_ASSEMBLY=toy docker compose up -d --force-recreate redis api worker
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
CRISPR_ASSEMBLY=GRCh38 docker compose up -d --force-recreate worker
```

The existing API and Redis containers can remain running. Use the same API
commands shown above after the worker has restarted.

## Scores and output fields

| Field | Meaning |
| --- | --- |
| `chrom`, `start`, `end` | Contig and 0-based half-open target coordinate. |
| `strand` | `+` or `-` guide strand. |
| `target` | 20-nt candidate in guide 5'->3' orientation. |
| `pam` | PAM in guide orientation; accepted sites are NGG-compatible. |
| `mismatches` | Hamming distance from query guide, 0--4. |
| `mit_score` | MIT/Hsu predicted relative single-site cleavage activity, 0--100; higher means greater predicted risk. |
| `mit_guide_specificity` | Aggregate 0--100 guide specificity; higher means more specific. |

CFD scoring is not implemented yet. It needs a reviewed mismatch/PAM lookup
table and is a planned task for Büşra.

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

## Development checklist for Büşra

Before starting a new feature:

1. Read [HANDOVER_BUSRA.md](HANDOVER_BUSRA.md) and
   [CURRENT_PROJECT_REPORT.md](CURRENT_PROJECT_REPORT.md).
2. Run the native test suite after changing engine or scoring code.
3. Rebuild affected Docker images after changing code or dependencies.
4. Confirm a toy API job reaches `DONE` before moving to chr22.
5. Keep large FASTA files, built indexes, local environments, and secrets out
   of Git; `.gitignore` and `.dockerignore` already enforce this.
