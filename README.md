# CRISPR-Cas9 Guide Design and Off-Target Search

A web application and API that answers one question about a CRISPR guide:
**where else in the genome will it cut?**

Give it a gene symbol or a 20-letter guide. It designs candidate guides, searches
an indexed genome for every site that matches the guide or nearly matches it,
scores how risky each site is with three different scorers, and shows the result
as an interactive alignment, a double helix, a genome browser and charts.

```text
Browser -> FastAPI -> Redis queue -> Celery worker -> C++ / SeqAn3 FM-index
                                                    -> MIT + CFD + CNN-BiLSTM scoring
                                                    -> JSON result -> interactive page
```

This is a research and teaching prototype. Its scores rank off-target risk; they
are not a clinical safety decision.

---

## Contents

1. [What it does](#what-it-does)
2. [Scope and limits](#scope-and-limits)
3. [How it works](#how-it-works)
4. [The scorers and how well they work](#the-scorers-and-how-well-they-work)
5. [The web interface](#the-web-interface)
6. [API reference](#api-reference)
7. [Run it](#run-it)
8. [Run against human chromosome 22](#run-against-human-chromosome-22)
9. [Tests](#tests)
10. [Configuration](#configuration)
11. [Repository layout](#repository-layout)
12. [Stop and reset](#stop-and-reset)
13. [Datasets](#datasets)
14. [Credits](#credits)

---

## What it does

**1. Designs guides from a gene symbol.** `HBB`, `EMX1`, `TP53` and so on are
resolved through Ensembl (UCSC if Ensembl is unreachable). The tool takes the
canonical transcript, lists every 20-letter stretch in its exons that is followed
by an NGG PAM, and attaches GC content, position along the transcript, a
rule-based filter score and warnings (extreme GC, poly-T, a C at the 3' end).
HBB returns 121 candidates.

**2. Searches a genome for every near-match.** A guide goes to a queued worker
that searches a prebuilt FM-index for sites within up to four substitutions, on
both strands, and keeps only those with a valid NGG PAM. Each hit carries its
coordinates, strand, PAM, mismatch count and an alignment string.

**3. Scores every site three ways.** MIT (Hsu et al. 2013), CFD (Doench et al.
2016) and a CNN-BiLSTM model trained for this project, which also reports which
guide positions it relied on (attention). Each guide also gets one aggregate MIT
specificity score from 0 to 100.

**4. Ranks guides by what the scan found.** `Scan top N` runs a batch search over
the shortlist and re-ranks it by measured specificity, with off-target count,
worst CFD and worst model score per guide. Every column sorts.

**5. Lets you see the match.** The guide is drawn as a base-paired duplex and as a
double helix, with the PAM, the seed region and the Cas9 cut marked. Any
off-target site can be aligned against the guide letter by letter, with
substitutions crossed and the seed ones counted. A genome browser zooms from the
whole gene down to single bases, with the guide drawn under the reference and
differing bases highlighted.

**6. Presents itself.** `/present.html` is an eleven-slide walkthrough of the idea,
the pipeline, the search algorithm, the results, the comparison, the scores, the
evaluation, how the model departs from CFD, and a complete statement of limits,
driven by live results from the API. Two buttons on the first slide run a ready
example: one on the toy genome, one on human chromosome 22.

**7. Runs reliably.** Duplicate requests are coalesced, results are cached by a
hash of the guide, mismatch limit, index and scoring version, jobs can be
followed by polling or server-sent events, and 70 tests cover scoring, the job
lifecycle and the result contract.

---

## Scope and limits

What it covers:

- SpCas9 with an **NGG PAM**, a 20-letter guide, **both strands**, up to **4
  substitutions** (the default is 3).
- Gene lookup for human genes through Ensembl or UCSC.
- Any genome you can index. Validated on a synthetic toy genome and on human
  chromosome 22.

What it does not cover, and the page says so wherever it matters:

- **No bulges** (insertions or deletions between guide and site) and **no
  non-NGG PAMs**. Within the project's training data the engine can reach only
  7.9% of CHANGE-seq off-targets and 56.0% of GUIDE-seq off-targets. Everything
  it misses is invisible to every score.
- **A guide is only clean where the index looked.** Results state the searched
  contigs. Indexing a whole GRCh38 needs more than 100 GB of RAM, so chromosome
  22 is the largest real target on a 16 GB computer.
- **The toy index is synthetic.** Its coordinates and scores are not biological.
  The interface flags it.
- **Scores rank, they do not predict probabilities.** The model was trained on
  47.5% positives and tested on 6.6%, so its output is uncalibrated.
- **No statistical difference is established between CFD and the trained model.**
  Only their advantage over MIT is.
- **Results are temporary.** Job results live in Redis for 24 hours. Export the
  CSV if you need a record.

---

## How it works

**Search.** `build_index` turns a FASTA file into an FM-index (SeqAn3, C++). Each
worker loads it read-only into memory and shares it across threads. A search looks
the 20-letter guide up in the index, allowing up to the requested number of
substitutions, on the forward strand and on its reverse complement. The index
means the genome is never compared with the guide one position at a time. Each
candidate is then checked for a valid PAM.

**Job lifecycle.** The page sends the guide to FastAPI, which validates it and
answers at once with a job ID. The job waits in Redis; a Celery worker runs the
search and the scoring and stores the result. The page polls the job or follows
its event stream until it is `DONE`. Job IDs are content-addressed: the same
guide, mismatch limit, assembly, index ID and scoring version always map to the
same job.

**Coordinates.** Hits use 0-based half-open coordinates. `target` and `pam` are
written 5' to 3' on the guide's strand, so a minus-strand hit reads as the guide
reads it, not as the forward reference does.

**Guide geometry.** A guide is 20 positions. The PAM follows position 20. Cas9
cuts bluntly between positions 17 and 18, three letters from the PAM. Positions
11 to 20 are the **seed**, where a difference is tolerated least.

---

## The scorers and how well they work

| Score | Range | Source |
| --- | --- | --- |
| `mit_score` | 0 to 100 | Hsu et al. 2013 position-weighted mismatch penalty. |
| `cfd_score` | 0 to 1 | Doench et al. 2016. Also weights *which* letters are paired, not just where. |
| `model_score` | 0 to 1 | CNN-BiLSTM with attention, trained for this project. |
| `mit_guide_specificity` | 0 to 100 | Aggregate for the whole guide. Higher means fewer risky look-alikes. |

For the three per-site scores, higher means higher predicted off-target activity.

**Verification.** The CFD implementation matches a port of the CRISPOR reference
on 50,000 random triples (maximum deviation 5e-7). The MIT implementation matches
CRISPOR on 20,000 random targets (maximum deviation 5e-5).

**The model.** Each site is encoded as a 20 by 16 grid (one column per position,
one row per guide-letter and genome-letter pairing). Two 1D convolutions read
local context, a bidirectional LSTM carries information along the guide, and
additive attention pools positions and shows what the model used. It has 68,929
parameters and trains in under a minute on a CPU. It was trained on CHANGE-seq
data from CRISPR-Bulge and tested on a different assay, GUIDE-seq (58 guides, 851
real off-target sites).

| Scorer | AUROC | 95% interval |
| --- | ---: | --- |
| Mismatch count | 0.709 | 0.687 to 0.748 |
| MIT | 0.808 | 0.786 to 0.858 |
| CFD | 0.871 | 0.850 to 0.889 |
| CNN-BiLSTM | 0.901 | 0.873 to 0.927 |

Intervals come from resampling guides, not sites, because sites under one guide
are not independent.

What the evaluation supports:

- CFD and the model both beat MIT at ranking real off-targets.
- The model still beats MIT when the test guides are withheld from its training.
- Its attention rises toward the PAM and agrees with the independently measured
  MIT position weights (Spearman r = 0.89), and that pattern disappears when the
  training labels are shuffled.
- All three scorers' guide-level risk tracks the off-target burden GUIDE-seq
  measured (Spearman rho 0.52 to 0.67).

What it does not support: that the model beats CFD (inside the margin of error),
and that chromatin accessibility improves ranking. Accessibility is associated
with real cellular off-target activity (1.26 times higher, p = 3e-9, with an
in-vitro control showing no effect) but adding it to the scorers did not help.

---

## The web interface

With the stack running, open **http://localhost:8000**.

| Page | Purpose |
| --- | --- |
| `/` | The working tool: gene lookup, candidate table, genome browser, scans, charts, CSV. |
| `/present.html` | The slide-style walkthrough for explaining the project. |
| `/docs` | Interactive API documentation. |

**Working tool.** Enter a gene, review the candidates, select one to mark its cut
site in the genome browser, and scan it. The scan result includes the duplex and
helix views, a three-frame codon track, the guide-versus-site alignment, the
off-target table (exportable as CSV), a mismatch-count chart, the model's
attention per position and a chromosome map of every match. Selecting a base,
codon or attention bar highlights that position in every panel at once. Every
chart has a table view. A scan can be started from a link:

```text
http://localhost:8000/?gene=HBB
http://localhost:8000/?spacer=GAGTCCGAGCAGAAGAAGAA
```

**Genome browser.** Scroll or use the buttons to zoom, drag to pan, click a guide
to select it. Zoomed in far enough, the reference letters appear with the guide
aligned beneath them and the differing letters in red. It reads only what the API
returns and contacts no external genome service.

**Presentation.** Eleven full-screen slides. Arrow keys move between slides, `[` and
`]` change the matching site, `V` switches between side-by-side letters and the
double helix, and a button switches between dark and light. Every number is read
from the live API. The model slides quote the project's own evaluation. A pill in the top bar always
states which index the page is searching (toy genome or chromosome 22 only).

```text
http://localhost:8000/present.html?spacer=GAGTCCGAGCAGAAGAAGAA&slide=5&view=helix
```

The interface is plain HTML, CSS and JavaScript in `api/app/static`, with no build
step. The directory is mounted into the API container, so editing it needs only a
page refresh.

---

## API reference

Base path `/api/v1/grna`.

| Method and path | Purpose |
| --- | --- |
| `POST /search` | Submit one guide. Body: `{"query": "<20 letters>", "max_mismatch": 0-4}`. Returns a job ID. |
| `POST /search/batch` | Submit up to 100 guides at once. |
| `GET /jobs/{job_id}` | Job status (`QUEUED`, `RUNNING`, `DONE`, `FAILED`) and, when done, the result. |
| `GET /jobs/{job_id}/events` | The same job as a server-sent event stream. |
| `POST /design` | Body: `{"gene": "HBB"}`. Returns candidate guides and the reference sequence it fetched. |
| `GET /healthz`, `GET /readyz` | Liveness, and readiness (checks Redis). |

Each hit in a result:

| Field | Meaning |
| --- | --- |
| `chrom`, `start`, `end` | Contig and 0-based half-open coordinates. |
| `strand` | `+` or `-`. |
| `target`, `pam` | The site and its PAM, 5' to 3' on the guide's strand. |
| `mismatches` | Substitutions from the guide, 0 to 4. |
| `alignment` | `\|` per matching letter, `X` per substitution. |
| `mit_score`, `cfd_score` | The two published scores. |
| `model_score`, `attention` | The trained model's score and 20 per-position weights. Absent if the model did not load. |

The result also carries `n_hits`, `hits_by_mismatch`, `assembly`, `index_id`,
`searched_contigs`, `elapsed_s`, and `scoring` (which scorers ran, their versions,
and `mit_guide_specificity`).

---

## Run it

You need **Docker with Compose** and about 16 GB of RAM. Nothing else is required to
run the project; Docker builds the C++ engine for you.

All commands run from the repository root.

### Linux, macOS, or Windows with WSL2

On Windows, install WSL2 (`wsl --install -d Ubuntu`) and Docker Desktop with WSL
integration enabled, keep the repository in the WSL home directory (not under
`/mnt/c`), and run the commands below in the Ubuntu terminal. `docker version`
must show both a **Client** and a **Server** section.

```bash
# 1. Make the small synthetic genome (about 4 Mb, with planted target sites)
python3 scripts/prepare_fasta.py toy

# 2. Build the images
docker compose build

# 3. Build the genome index into a Docker volume
FASTA_NAME=toy.fa docker compose --profile tools run --rm index-builder

# 4. Start Redis, the API and the worker
CRISPR_ASSEMBLY=toy CRISPR_INDEX_ID=toy-v1 CRISPR_INDEX_CONTIGS=toy1,toy2 \
  docker compose up -d redis api worker

# 5. Check it
curl -s http://localhost:8000/readyz        # {"status":"ready"}
```

Then open **http://localhost:8000**.

On CachyOS or Arch, `bash scripts/setup_cachyos.sh` installs the toolchain and also
builds and tests the native engine outside Docker.

### Try a search from the command line

```bash
curl -s -X POST http://localhost:8000/api/v1/grna/search \
  -H "Content-Type: application/json" \
  -d '{"query":"GAGTCCGAGCAGAAGAAGAA","max_mismatch":4}'
# copy the job_id from the answer:
curl -s http://localhost:8000/api/v1/grna/jobs/<job_id>
```

On the toy genome this returns 5 hits: 2 exact (one on each strand), none at 1
substitution, and one each at 2, 3 and 4. Exact hits score 100 and are left out of
the specificity aggregate.

Gene design needs internet access. A gene such as HBB designs normally on the toy
stack, but scanning one of its guides finds 0 hits, because the toy genome
contains no human sequence. To see real off-targets for a gene, use chromosome 22
below, or scan a guide that is planted in the toy genome as shown above.

### Windows PowerShell (Docker commands only)

```powershell
python scripts/prepare_fasta.py toy
docker compose build
$env:FASTA_NAME = "toy.fa"
docker compose --profile tools run --rm index-builder
$env:CRISPR_ASSEMBLY = "toy"; $env:CRISPR_INDEX_ID = "toy-v1"; $env:CRISPR_INDEX_CONTIGS = "toy1,toy2"
docker compose up -d redis api worker
```

---

## Run against human chromosome 22

Chromosome 22 is a real reference small enough for a 16 GB computer.

```bash
python3 scripts/prepare_fasta.py chr22          # downloads about 51 Mb
FASTA_NAME=chr22.fa docker compose --profile tools run --rm index-builder
CRISPR_ASSEMBLY=GRCh38 CRISPR_INDEX_ID=chr22-v1 CRISPR_INDEX_CONTIGS=chr22 \
  docker compose up -d --force-recreate api worker
```

This **overwrites the index volume** of the Compose project you run it in. To keep
a toy index and a chromosome 22 index side by side, give each its own project name
with `docker compose -p <name> ...`.

**Demo setup with both stacks side by side.** The toy stack uses port 8000 and a
chromosome 22 stack uses port 8001 (`API_PORT`). The two example buttons on the
first slide switch between them, so start both before presenting:

```bash
# toy (port 8000)
CRISPR_ASSEMBLY=toy CRISPR_INDEX_ID=toy-round2 CRISPR_INDEX_CONTIGS=toy1,toy2 \
  docker compose -p yakup_acceptance up -d
# chromosome 22 (port 8001); build its index first, in its own project
FASTA_NAME=chr22.fa docker compose -p crispr_chr22 --profile tools run --rm index-builder
API_PORT=8001 CRISPR_ASSEMBLY=GRCh38 CRISPR_INDEX_ID=chr22-v1 CRISPR_INDEX_CONTIGS=chr22 \
  docker compose -p crispr_chr22 up -d
```

The chromosome 22 example guide `CTCCTTCTCACTGCGTGAGG` lies in the gene NEFH: it has
one exact match and five off-target sites with substitutions. If you switch git
branches, recreate the api container (`up -d --force-recreate api`), because the
static files are bind-mounted.

`CRISPR_ASSEMBLY` and `CRISPR_INDEX_ID` are labels and cache keys. They do not
choose the reference: the index in the volume does. Change `CRISPR_INDEX_ID`
whenever the index contents change, and set `CRISPR_INDEX_CONTIGS` so results state
what was searched. Whole GRCh38 needs more than 100 GB of RAM to index.

### Limits, stated plainly

- **Only chromosome 22 is searched** on the human stack, because indexing the whole
  human genome needs more than 100 GB of RAM. A guide is only "clean" in what was
  searched; off-targets on other chromosomes are not seen.
- **Search reach:** NGG PAMs, both strands, at most 4 substitutions, no bulges. It
  reaches 7.9% of CHANGE-seq and 56.0% of GUIDE-seq off-targets; every score is
  blind to the rest.
- **Model versus CFD.** CFD multiplies one published weight per mismatch (and a PAM
  term, always 1.0 here). The model reads the whole 20-position pattern, so it can
  weigh neighbouring mismatches differently. Across all site pairs the model is
  ahead (AUROC 0.901 against 0.871); at the top of the ranking, where guide choice
  happens, CFD is marginally ahead (AUPRC 0.433 against 0.431).
- **We cannot show a real difference** between them: the test is 58 guides (851
  positives); the AUPRC difference is +0.014 with a 95% interval of -0.126 to
  +0.142 (p = 0.954), and the AUROC difference +0.031 (-0.001 to +0.061, p = 0.066).
  Test guides overlap training guides; with them withheld the model's AUPRC falls
  to 0.373, the level of MIT. The model is also uncalibrated (47.5% positives in
  training, 6.6% in test).
- The toy genome has planted answers: it proves the search is correct, not that it
  works on real DNA. No wet-lab experiment was run; results expire after 24 hours.

---

## Tests

70 tests cover scoring, the job lifecycle, cache identity, readiness, event-stream
timeouts and the result contract. They need no Redis, no broker and no Docker,
but they do need **Python 3.11 or newer**: the pinned test client `httpx2`
publishes no wheel for 3.10 or older, so `pip install` fails there with
`No matching distribution found for httpx2==2.16.0`.

```bash
python3 -m venv .venv-test
.venv-test/bin/pip install -r requirements-dev.txt
.venv-test/bin/pytest tests/ -q
```

Install `requirements-dev.txt` on its own, not together with `requirements.txt`.

If the host Python is older than 3.11, run the suite in a container instead:

```bash
docker run --rm -v "$PWD:/w:ro" -w /tmp python:3.11-slim \
  bash -c "pip install -q -r /w/requirements-dev.txt && cp -r /w/tests /w/api /w/worker . && pytest tests -q"
```

To check the native engine against planted ground truth (needs the CachyOS setup
or the native build; Docker alone does not run it):

```bash
.venv/bin/python scripts/test_engine.py --module-dir build --fasta data/fasta/toy.fa --rebuild
```

It should end with `ALL OK`.

---

## Configuration

| Variable | Default | Meaning |
| --- | --- | --- |
| `CRISPR_ASSEMBLY` | `GRCh38` | Label stored with results. Use `toy` for the toy genome. |
| `CRISPR_INDEX_ID` | `default` | Separates cached results between indexes. Change it when the index changes. |
| `CRISPR_INDEX_CONTIGS` | empty | Comma-separated contigs the index covers, shown with every result. |
| `CRISPR_SCORING_VERSION` | `4` | Bump when scoring or the result shape changes. |
| `WORKER_MEM_LIMIT` | `4g` | Worker memory limit. Raise it for larger genomes. |
| `SSE_MAX_DURATION_S` | `900` | Longest an event stream stays open. |

The Python dependencies are exact pins: `requirements.txt`, and
`requirements-runtime.lock` (hash-verified, used by the images). The training and
analysis pipeline in `ml/` has its own `requirements-ml.txt` on Python 3.11.

---

## Repository layout

```text
api/            FastAPI service, gene design, and the web interface
  app/static/     index.html, app.css, app.js, viz.js, browser.js   (working tool)
                  present.html, present.css, present.js             (presentation)
worker/         Celery worker, MIT and CFD scoring, ONNX model runtime
                offtarget.onnx (+ .data, .json): the trained model that is served
engine/         C++ / SeqAn3 FM-index search and index builder
ml/             Data preparation, model, training, evaluation, ONNX export,
                chromatin accessibility analysis, saved models and reports
scripts/        Genome preparation, native engine test, CachyOS setup
tests/          Python test suite
docker-compose.yml
```

To retrain the model, create a Python 3.11 environment with
`requirements-ml.txt`, run `ml/prepare_data.py` and `ml/train_model.py`, then
re-export with `ml/export_onnx.py` and rebuild the worker image. The ONNX graph
and its `.data` file must both be present, or the worker silently serves only MIT
and CFD.

---

## Stop and reset

```bash
docker compose down          # stop; keeps the Redis and genome-index volumes
docker compose down -v       # DELETES the index and cached results; rebuild afterwards
```

---

## Datasets

Training and evaluation data are not committed to this repository; they are
downloaded from their original sources.

**Off-target measurements — CRISPR-Bulge.** CHANGE-seq (training) and GUIDE-seq
(independent test), reprocessed by Yaish and Orenstein.

- Data and code: https://github.com/OrensteinLab/CRISPR-Bulge
- Paper: O. Yaish and Y. Orenstein, "Generating, modeling and evaluating a
  large-scale set of CRISPR/Cas9 off-target sites with bulges," *Nucleic Acids
  Research*, 52(12):6777–6790, 2024. https://doi.org/10.1093/nar/gkae428
- Original experiments: C. R. Lazzarotto et al., "CHANGE-seq reveals genetic and
  epigenetic effects on CRISPR-Cas9 genome-wide activity," *Nature
  Biotechnology*, 38(11):1317–1327, 2020.
  https://doi.org/10.1038/s41587-020-0555-7
- Files used, relative to the CRISPR-Bulge `files/datasets` folder:
  - `CHANGEseq/include_on_targets/CHANGEseq_CR_Lazzarotto_2020_dataset.csv`
  - `GUIDEseq/include_on_targets/GUIDEseq_CR_Lazzarotto_2020_dataset.csv`
  - Pass the folder to `ml/prepare_data.py --root <path>`.

**Chromatin accessibility — ENCODE.** ATAC-seq tracks in primary T cells, to
match the cell type of the CHANGE-seq and GUIDE-seq experiments.

- Portal: https://www.encodeproject.org/
- Accessions used: ENCFF093FUQ and ENCFF978UJN
- `python3 ml/encode_setup.py --search` lists candidate tracks;
  `--download ENCFFxxxxxx` fetches one into `ml/encode/`.

**Reference genome.** Human chromosome 22 (GRCh38/hg38), downloaded by
`scripts/prepare_fasta.py chr22` from
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr22.fa.gz
The toy genome is generated locally by `scripts/prepare_fasta.py toy` and is
synthetic.

**Gene annotation at runtime.** Gene symbols are resolved through the Ensembl
REST API (https://rest.ensembl.org/), with the UCSC Genome Browser API
(https://api.genome.ucsc.edu/) as a fallback.

**Scoring reference implementations.** MIT and CFD weights were verified against
the CRISPOR project: http://crispor.org

---

## Credits

Yakup: C++ search engine and index, API and job orchestration, Docker workflow,
MIT scoring, toy-genome validation.
Büşra: CFD scoring, the trained model and its evaluation, gene-to-guide design,
and the original web interface.

Method references: Hsu et al. 2013 (MIT), Doench et al. 2016 (CFD), Yaish and
Orenstein 2024 (CRISPR-Bulge data), CRISPOR (reference implementations used for
verification), SeqAn3 (FM-index).
