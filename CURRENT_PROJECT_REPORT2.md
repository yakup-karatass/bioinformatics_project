# Current Project Report 2

## Status: complete pipeline, gene symbol to ranked guides, validated on chr22

The prototype described in `CURRENT_PROJECT_REPORT.md` searched a 20-nt guide
against an index and returned MIT-scored hits. It now starts from a gene
symbol, returns candidate guides, scans them against the genome, scores every
site with three independent methods, and ranks the shortlist by what the scan
measured rather than by the sequence alone.

```text
gene symbol -> Ensembl (MANE transcript) -> candidate guides
                                              |
                                              v
Client -> FastAPI -> Redis -> Celery worker -> C++/SeqAn3 engine
                                              |
                                              +-> MIT + CFD + CNN-BiLSTM (ONNX)
                                              |
                                              v
                              scored JSON -> page: browser, risk map, CSV
```

Both halves of the task split are in place. Yakup built the genome scanning
and indexing, the PAM and mismatch handling, and the backend and API. Büşra
built the scoring models, the epigenetic analysis, and the interface.

## What each component does

| Component | Responsibility | Owner |
| --- | --- | --- |
| FastAPI (`api/`) | Validates 20-nt guides, returns a job ID immediately, coalesces duplicate requests, exposes status, SSE and batch endpoints. | Yakup |
| Redis | API job claims and status (db 2), Celery broker (db 0) and result backend (db 1). | Yakup |
| Celery worker (`worker/`) | Preloads one read-only genome index and one ONNX graph, executes scans in shared-memory threads, adds scoring. | Yakup / Büşra |
| C++ engine (`engine/`) | SeqAn3 bidirectional FM-index; 20-nt sites with 0--4 substitutions on both strands, then PAM verification. | Yakup |
| Index builder | Converts a FASTA into `index.fm` and `genome.bin` in the Docker volume. | Yakup |
| Scoring (`worker/scoring.py`, `worker/cfd_table.json`) | MIT and CFD per hit, plus aggregate guide specificity. | Yakup (MIT) / Büşra (CFD) |
| Model serving (`worker/model_runtime.py`, `worker/encoding.py`) | Loads the exported network once per process and scores every hit in one batch. | Büşra |
| Guide design (`api/app/guide_design.py`) | Gene symbol to candidate guides through the Ensembl REST API, falling back to UCSC. | Büşra |
| Interface (`api/app/static/`: `index.html`, `app.css`, `app.js`, `viz.js`, `browser.js`) | Single page: candidates, genome browser, off-target table, mismatch spectrum, attention, chromosome map, CSV, batch scan, and an interactive sequence explorer (duplex, helix, codon track, per-site alignment) with one shared position focus. | Büşra |
| Training pipeline (`ml/`) | Data preparation, model, training, ENCODE accessibility analysis, scorer comparison, ONNX export. | Büşra |

## Search interpretation

Unchanged from the first report. The engine searches the supplied 20-nt
protospacer without its PAM; `+` strand requires `NGG` immediately after the
target, `-` strand requires the corresponding `CCN` before it in the forward
reference, with output converted back to guide 5'->3' orientation.
Coordinates are 0-based and half-open. `max_mismatch` accepts 0--4
substitutions; insertions and deletions are not modelled.

This orientation guarantee matters more now than it did: MIT, CFD and the
neural model are all position-specific, and all three read the same `target`
string.

## Latest toy validation result

The acceptance run was repeated after the scoring and model changes, to
confirm the contract did not drift:

| Mismatches | Hits | Meaning |
| ---: | ---: | --- |
| 0 | 2 | Exact matching planted target sites, one on each strand. |
| 1 | 0 | No accepted one-mismatch toy site. |
| 2 | 1 | Valid off-target with a `CGG` PAM. |
| 3 | 1 | Valid off-target on the reverse strand with a `GGG` PAM. |
| 4 | 1 | Valid off-target included only at a four-mismatch search limit. |
| Total | 5 | Exactly matches the toy ground-truth test at `max_mismatch=4`. |

`assembly: "toy"`, `scoring_version: 4`, `model_available: true`. The chr22
index was backed up before the toy index overwrote the Docker volume and
restored afterwards, byte for byte.

## Scores returned today

Three scorers now run on every hit. They are listed in the response under
`scoring.models`, with the third labelled `(this project)`: MIT and CFD are
published, independently validated methods and ours is not. Three unlabelled
numbers side by side would read as three literature scores.

### Per-hit MIT score: `mit_score`

Unchanged. MIT/Hsu et al. (2013) relative predicted cleavage activity, 0--100,
higher meaning greater predicted off-target activity. Verified against
CRISPOR's `calcHitScore` on 20,000 random targets, maximum deviation 5e-5.

### Per-hit CFD score: `cfd_score`

CFD (Doench et al. 2016) weights each mismatch by the RNA:DNA pair as well as
its position, which is the information MIT discards. The table was taken from
`maximilianh/crisporWebsite/CFD_Scoring` -- 240 mismatch weights and 16 PAM
weights -- and is stored as a versioned data file so the response can state
which table produced a score (`cfd_table_version: "nbt.3437-CFD"`).

Verified against a faithful port of CRISPOR's `cfd-score-calculator.py` on
50,000 random guide/target/PAM triples; maximum deviation 5e-7. Scale is 0--1.

Because the engine accepts only NGG PAMs, the CFD PAM term is always 1.0 in
production; CFD's contribution here comes entirely from mismatch identity.

### Per-hit model score: `model_score`, with `attention`

A CNN-BiLSTM with additive attention, 68,929 parameters, trained on the
reachable subset of the CRISPR-Bulge release. Scale is 0--1. Each hit also
carries the 20 per-position attention weights, which is the only inspectable
view of what the model used.

On the GUIDE-seq test set:

| Scorer | AUPRC | AUROC |
| --- | ---: | ---: |
| Mismatch count alone | 0.2707 | 0.7087 |
| MIT (Hsu et al. 2013) | 0.3735 | 0.8081 |
| CFD (Doench et al. 2016) | **0.4331** | 0.8709 |
| CNN-BiLSTM + attention | 0.4310 | **0.9013** |

Those figures come from a split in which all 58 test guides also appear in
training under the other assay. Retraining with them withheld -- 42 training
guides instead of 88 -- drops the model to AUPRC 0.3733 and AUROC 0.8862.

Resampling guides (2,000 draws, `ml/compare_scorers.py`) then settles what
can be claimed. **The model and CFD each beat MIT on AUROC**, with intervals
excluding zero on either split. **Neither beats the other**: on the strict
split the AUROC difference between them is +0.0152 [-0.0179, +0.0450]
(p = 0.357) and the AUPRC difference is -0.0449 (p = 0.668). The model's
AUPRC lands on MIT's (0.3733 against 0.3735).

The reversal worth noting: correlation with the off-target burden GUIDE-seq
measured per guide puts the model best of the three with the shared guides in
training (0.666) and worst without them (0.518), while MIT and CFD do not
move. Full tables in `ML_PIPELINE_REPORT.md`.

The model's AUPRC interval is also the widest, [0.3207, 0.5784] against CFD's
[0.3717, 0.4965]: it reaches the same central value less reliably across
guides.

Attention recovers the seed region without being told about it: mean
attention correlates with the independently measured MIT position penalties at
Spearman r = 0.892 (p = 1.2e-07), and retraining on permuted labels collapses
the profile to r = -0.021. Full detail in `ML_PIPELINE_REPORT.md`.

### Aggregate MIT guide specificity: `mit_guide_specificity`

Unchanged, 0--100, higher is more specific, exact matches excluded. This is
what the batch scan ranks on by default.

### Serving the model

The checkpoint is exported to ONNX (`ml/export_onnx.py`) and served with
onnxruntime rather than PyTorch: roughly 50 MB against 2 GB in an image that
is rebuilt constantly. The exported model is 11 KB of graph plus 273 KB of
weights.

The export verifies itself against PyTorch on a batch size it never saw, and
deletes its own output and exits non-zero if the deviation exceeds 1e-5. The
current export agrees to 3.0e-07 on the score and 8.9e-08 on attention.

The worker degrades rather than failing: a missing or unreadable graph logs a
warning and the worker keeps serving MIT and CFD, with
`scoring.model_available: false` telling the client what happened. Encoding
lives in `worker/encoding.py` and is imported by both training and serving, so
the two cannot drift apart silently.

## Gene to guides: `POST /api/v1/grna/design`

The tool previously required a 20-nt string, which assumes the user has
already chosen a guide. It now accepts a gene symbol, resolves it through the
Ensembl REST API, takes the MANE Select transcript, and returns every NGG-PAM
20-mer in its exons with GC content, position within the transcript, a
rule-based filter score and warnings (poly-T Pol III terminator, extreme GC,
homopolymer, late exon). HBB returns 121 candidates.

The rule-based score is explicitly not an efficiency model. It is a sequence
filter and says nothing about where else in the genome a guide binds. The
interface says so where the score is displayed.

If Ensembl cannot be reached, the same resolution is done through the UCSC
REST API instead, and the response says which service answered so the page
can tell the user. Ensembl returned 503 twice during development, and without
a second source the tool cannot resolve a gene at all -- it stops before it
starts. UCSC's MANE Select transcript is the same transcript Ensembl's
canonical flag picks for the genes this tool targets.

The two services disagree about coordinates, and getting that wrong would
shift every guide by one base while still producing plausible output. UCSC
track records are half-open (0-based start, 1-based end) and Ensembl is
1-based inclusive, so the conversion is done once at the adapter boundary and
the rest of the module only sees Ensembl's convention. It is checked against
a known value rather than only for internal consistency: HBB's three exons
come back as 628 bp in total, which is the length of NM_000518.5.

Robustness work this required, all of it driven by failures seen in
development: exon sequences are fetched in one batched
`POST /sequence/region/human` per 50 regions, because CFTR's 27 exons as
separate requests timed out; responses are cached on disk and retried with
exponential backoff, because Ensembl returned 503 twice; `gene_fraction` is
measured against the canonical transcript rather than the gene record, which
had made HBB read 60% instead of 4%.

## Interface

Served from the API at `/`. Plain HTML, CSS and JavaScript in five files, no
framework and no build step, which the whole team can edit.

| Section | What it shows |
| --- | --- |
| 1. Target gene | Gene symbol, optional introns; resolved locus and candidate count. |
| 2. Candidate guides | The shortlist, every column sortable, with a batch scan control. |
| 3. Genome browser | The project's own browser, drawn from the API's data: gene, candidate guides and matched sites as tracks, with zoom, pan, and a base-level reference carrying the query aligned beneath it. |
| 4. Off-target analysis | Per-site table with mismatched bases coloured, all three scores, CSV export. |
| What the model attends to | Attention weights with the mismatched positions ticked underneath. |
| Where in the genome | All 24 chromosomes to scale, every match placed, coloured by CFD. |

IGV.js was removed. `igv.createBrowser(el, {genome: "hg38"})` hangs here: it
never resolves, never rejects, and logs nothing, which is what "the genome
browser is not working" turned out to be. It was replaced by `browser.js`,
about 600 lines drawing SVG from the project's own data, which also removes a
remote dependency and the pretence that hg38 coordinates describe a toy index.
The design response now carries a `windows` field, the reference sequence it
already fetched, so the browser can show nucleotides; away from the gene the
sites' own bases from the scan stand in.

Four decisions in this section were made to stop the page claiming more
than the data supports:

- The attention caption is generated from the result, not fixed. An earlier
  fixed caption asserted that the model weights PAM-proximal positions most
  heavily. That is true of the mean over the test set and false for many
  individual guides, and the page was showing it next to charts that
  contradicted it.
- The attention panel is hidden when a guide has no off-target sites. It
  previously kept the previous guide's chart on screen, attributing it to the
  wrong guide.
- An unscanned guide and a guide whose scan failed both read as `—`, never as
  zero off-targets. A false zero in that column would be the most dangerous thing on the
  page.
- The summary line under the shortlist states the ranking it is
  actually showing. It read "ranked by MIT specificity" and kept
  saying so after a column header was clicked, asserting an order the
  table no longer had.

## Ranking the shortlist by measured risk

"Scan top N" submits the shortlist through the existing batch endpoint,
follows every job, and re-ranks the table by measured MIT specificity, adding
off-target count, worst CFD and worst model score per guide. A guide with more
than one perfect match is flagged: no score expresses that a guide cuts a
second locus as cleanly as the target.

Every column sorts, because the three scorers disagree about which guide is
risky.

### Worked example: HBB, top 10 candidates

| Spacer | PAM | Specificity | Off-targets | Worst CFD | Worst model |
| --- | --- | ---: | ---: | ---: | ---: |
| CATGGTGCATCTGACTCCTG | AGG | 99.9 | 1 | 0.098 | 0.259 |
| TCTGCCGTTACTGCCCTGTG | GGG | 99.7 | 2 | 0.551 | 0.194 |
| GCAACCTCAAACAGACACCA | TGG | 99.7 | 4 | 0.135 | 0.122 |
| CACGTTCACCTTGCCCCACA | GGG | 99.5 | 2 | 0.172 | 0.202 |
| CTTGCCCCACAGGGCAGTAA | CGG | 99.4 | 5 | 0.182 | 0.916 |
| CGTTACTGCCCTGTGGGGCA | AGG | 99.2 | 5 | 0.240 | 0.785 |
| CTCAGGAGTCAGATGCACCA | TGG | 99.0 | 8 | 0.583 | 0.881 |
| TGCACCATGGTGTCTGTTTG | AGG | 98.9 | 5 | 0.322 | 0.795 |
| AGTCTGCCGTTACTGCCCTG | TGG | 98.4 | 4 | 0.203 | 0.596 |
| GTCTGCCGTTACTGCCCTGT | GGG | 98.0 | 3 | 0.163 | 0.621 |

Taking the three riskiest guides under each scorer yields six distinct
guides, only one of which all three agree on. The second-safest guide by MIT
specificity is the second-riskiest by CFD. At the safe end the picture is
better: MIT and CFD choose the same best guide, and the model puts that guide
second.

**Ten guides from one gene is an illustration, not a measurement**, and the
measurement has since been done properly over the 58 test guides
(`ml/compare_scorers.py`, section 5 of `ML_PIPELINE_REPORT.md`). It corrects
the impression this example gives. Across 58 guides the three scorers agree
moderately -- Spearman rho 0.652 (MIT vs CFD), 0.536 (MIT vs model) and 0.520
(CFD vs model), every interval excluding zero -- rather than weakly, as these
ten suggested.

What survives is the divergence at the extremes. Among the three riskiest
guides under each scorer, all three agree on one and seven distinct guides are
named out of nine picks; among the ten riskiest, 21 distinct guides out of
thirty. Moderate agreement overall with disagreement exactly where a user
looks is the case for sorting on any column rather than ranking on one
number.

### Does the ranking correspond to anything real?

The same study asked whether these guide-level measures track the off-target
burden GUIDE-seq actually found, per guide:

| Risk measure | vs validated off-targets | 95% CI |
| --- | ---: | --- |
| MIT specificity | +0.622 | [+0.448, +0.751] |
| Worst CFD | +0.564 | [+0.352, +0.734] |
| Worst model | +0.666 | [+0.483, +0.799] |

All three track it strongly. This is the first direct evidence that ranking
guides the way this interface ranks them corresponds to measured biology
rather than only to a published formula.

The model's higher correlation should not be read as the model winning: the
intervals overlap almost entirely, and all 58 guides appear in its training
data under a different assay, which MIT and CFD had no equivalent access to.

## Running modes and assembly label

Unchanged. `CRISPR_ASSEMBLY` selects the label only; it does not select an
index.

| Index used | Start worker with | Result label |
| --- | --- | --- |
| `toy.fa` | `CRISPR_ASSEMBLY=toy` | `toy` |
| hg38 chr22 FASTA | default, or `CRISPR_ASSEMBLY=GRCh38` | `GRCh38` |
| Full GRCh38 FASTA | `CRISPR_ASSEMBLY=GRCh38` | `GRCh38` |

The chromosome risk map hides itself under the toy index: synthetic
coordinates have no meaning on GRCh38 lanes.

## Verification completed

Carried over from the first report and still passing: engine compilation,
native toy test at mismatch limits 3 and 4, input validation, memory check,
scoring regression tests, health endpoint, Docker build and startup.

Added since:

- CFD verified against CRISPOR's reference on 50,000 random triples
  (maximum deviation 5e-7); MIT re-verified on 20,000 (5e-5).
- 66 tests pass with no services running. API tests cover duplicate
  submission, reference-aware content addressing, cached results,
  failed-job retry, all seven Celery states plus an unknown one, SSE
  completion, timeout and failure, readiness, batch fan-out and in-batch
  deduplication, the 100-query bound, and guide validation. Fifteen of them pin the
  shape of a scan result to `SCORING_VERSION`, so the response cannot
  gain or lose a field without the version bump that stops an older
  cached result being served in the new shape.
- `pip check` clean in both the API and worker images after the dependency
  changes.
- The documented toy acceptance result reproduced exactly after the scoring
  and model changes, with the chr22 index backed up and restored around it.
- ONNX export agrees with PyTorch to 3.0e-07 (score) and 8.9e-08 (attention).
- Guide-level resampling (2,000 draws) put confidence intervals on every
  AUPRC and AUROC figure and on their paired differences, replacing point
  estimates that had been reported without them.
- The interface was run end to end on Windows/WSL: gene lookup, candidate
  table, IGV tracks, single and batch scans, column sorting, CSV, the
  chromosome map and the attention panel.
- The engine returns no duplicate hits. The toy ground-truth test could not
  have shown this, because it compares hits as a set; across the ten top HBB
  candidates at four mismatches on chr22 there were 39 hits and 39 distinct
  (chrom, start, strand) triples.
- The Ensembl and UCSC paths were run against each other on HBB: same locus,
  same three exons, same 121 candidates with identical cut sites. The
  coordinate conversion was checked against a known value rather than for
  internal consistency alone -- HBB's exons sum to 628 bp, the length of
  NM_000518.5 -- because an off-by-one there would shift every guide while
  still producing plausible output.
- A chr22 search returns the full contract: three scorers listed,
  `model_available: true`, `scoring_version: 4`, and every hit carrying
  `mit_score`, `cfd_score`, `alignment`, `model_score` and 20 attention
  weights.
- The interface was exercised end to end on HBB (chr11) and NEFH (chr22):
  gene resolution, candidate generation, IGV tracks, single and batch scans,
  sorting, CSV export.

### Delivery reference and deployment warnings

**Reference.** chr22, declared rather than implied: `CRISPR_INDEX_ID=chr22`
and `CRISPR_INDEX_CONTIGS=22`, which the API returns and the page shows as
`GRCh38 (chr22 searched)`. Full GRCh38 indexing needs more than 100 GB peak
RAM, so it is out of reach on the machines this was built on; the toy index
remains a functional test only.

**Compiler warnings.** The worker build emits 14, and none of them come from
this project's code -- which matters because `CMakeLists.txt` compiles the
engine with `-Wall -Wextra`, so they would have shown up if they existed.
Thirteen are `-Winterference-size` from SeqAn3's `buffer_queue`, `latch` and
`reader_writer_manager` headers, reporting that
`std::hardware_destructive_interference_size` can vary with compiler version
or `-mtune`. They concern padding in SeqAn3's parallel structures, which this
project does not use; they arrive through an include chain.

The fourteenth is SeqAn3's own advisory that GCC below 12.3 may have bugs
that break its compilation. The builder image is `python:3.11-bookworm`,
which ships GCC 12.2. The build succeeds and the toy ground-truth test passes
at mismatch limits 3 and 4, which is the check that matters for search
correctness, but the advisory is a real one: before any production
deployment the builder should move to a base with GCC 12.3 or newer.

**Redis warnings.** None on WSL2 with Docker Desktop: 37 log lines, no
warning of any kind. The `vm.overcommit_memory` warning seen on the CachyOS
host comes from the host kernel rather than the container, so it is
environment-specific; set `vm.overcommit_memory=1` on any host that runs
this for real.

**Conclusion.** Acceptable for the prototype as it stands. Two changes belong
to a production deployment rather than to now: a builder image with GCC 12.3
or newer, and the host overcommit setting.

### A bug this found

Writing the router tests surfaced a live failure. `_submit` wrote the Redis
claim key before `send_task`, so a publish that raised left the key behind
with no task behind it, and every later submission of that guide read
`QUEUED` until the 24-hour TTL expired. It was not hypothetical: a clean
rebuild resolved kombu 5.7.0 against the pinned redis-py 5.0.8, `send_task`
raised on every call, and jobs hung until Redis was flushed by hand.

The key is now released on a failed publish, the request answers 503, and the
resubmit-on-failure recursion is bounded. The regression test reproduces the
original bug in 0.3 s. `kombu==5.5.4` is pinned, since `celery[redis]==5.4.0`
bounds it only at `<6.0`.

### A second one, and the test that stops it returning

Adding `index_id` and `searched_contigs` to the result changed its shape
without changing `SCORING_VERSION`. Job ids are content-addressed from the
guide, the mismatch limit and that version, so a guide searched before the
change came back from Redis in the old shape under the same id: the page
failed with `KeyError: 'index_id'` while nothing failed on the server. It is
the failure mode a content-addressed cache always has, and it is silent on
the side that serves it.

`tests/test_result_contract.py` now writes out the exact key sets of a result
-- top level, the `scoring` block and each hit -- and asserts the version
beside them, so the same change fails the suite with a message naming the
files to edit. It stubs the compiled engine and onnxruntime, so it runs on
`requirements-dev.txt` alone in about 0.3 s. A further test asserts that the
API's default and the worker's have not drifted apart: the job id is hashed
from the API's version, while the result carries the worker's.

Writing it found the same bug a second time. The version default was still 3
in `worker/tasks.py`, `api/app/config.py` and `docker-compose.yml`; only a
local `.env` was carrying the 4, so a clean clone still had it. All three are
now 4.

## Dependency and deployment maintenance

All runtime packages stay exact-pinned in root `requirements.txt`, now
including `kombu==5.5.4`, `numpy==2.1.3` and `onnxruntime==1.20.1`.

Test-only packages are in `requirements-dev.txt` and are installed **on their
own**, not alongside the runtime file: the runtime pins target the worker's
Python 3.11 image and have no wheels on a newer host interpreter, and the API
tests need neither.

The scripts used to reproduce model training and analysis have their own
Python 3.11 manifest, `requirements-ml.txt`. It includes the larger scientific
stack (PyTorch, pandas, SciPy, scikit-learn, pyBigWig, ONNX and ONNX Script),
while production inference continues to use ONNX Runtime only.

```bash
python3 -m venv .venv-test
.venv-test/bin/pip install -r requirements-dev.txt
.venv-test/bin/pytest tests/ -q
```

`api/app/static` is mounted into the API container, so an interface change
needs a page refresh rather than a rebuild. Those files are still `COPY`ed
into the image, so a built image remains self-contained.

Two generated files are committed against the project's own rule:
`worker/offtarget.onnx` and `worker/offtarget.onnx.data`. `COPY worker/` is
how the model reaches the image, and a checkout without them produces a worker
that silently serves only MIT and CFD. Both are required; the graph alone will
not load.

## Limits and next work

### Limits

- **Engine reach is the binding constraint on the science.** 7.9% of
  CHANGE-seq positives and 56.0% of GUIDE-seq positives are reachable; the
  rest are bulges, more than four substitutions, or non-NGG PAMs. Every recall
  figure is capped by this.
- Full GRCh38 indexing needs more than 100 GB peak RAM. chr22 is the local
  validation target, so every genome-wide number in this report is chr22-wide.
  The response carries `searched_contigs` and the chromosome map fades what
  the index does not cover, so a guide is never shown as clean on a contig
  that was never searched -- but the limit itself remains.
- All 58 GUIDE-seq test guides also appear in CHANGE-seq training. The test
  measures cross-assay generalisation, not generalisation to unseen guides.
- Model probabilities are uncalibrated: 47.5% positive in training against
  6.6% in test. They rank; they are not probabilities.
- No difference between CFD and the model is statistically established, on
  either metric. Only their advantage over MIT on AUROC is.
- Every interval is wide because the test set holds 58 guides. Analysis
  cannot fix a sample size.
- Chromatin accessibility is associated with real off-target activity
  (1.26x, p = 3.1e-09, with an in-vitro null control) but does not improve
  ranking under any combination tested. It is documented, not shipped.
- Completed jobs expire with the Redis TTL. The claim key and the result
  backend are both given 24 hours, but counted from different moments:
  the claim key is written when the job is submitted and the result
  when the task finishes, so the claim always expires first, by the
  duration of the scan. `get_job` and the SSE route both answer 404 on
  a missing claim key, so for that window a result still held in the
  backend is unreachable and the guide has to be scanned again.
- Job ids now include the assembly label, configured index ID and scoring
  version as well as the guide and mismatch limit. Change `CRISPR_INDEX_ID`
  whenever the mounted index contents change; these values separate cache
  entries but do not build or select the index.
- The UCSC fallback uses NCBI RefSeq Select where Ensembl uses its canonical
  flag. They agree on the genes tested here, but exon boundaries can differ
  between annotation releases, and the page says which source answered.
- MIT, CFD and the model are research-ranking outputs, not clinical safety
  verdicts.

### Next work

1. Decide whether Redis TTL-only job history is acceptable; if not, implement
   durable storage and test restart and expiry behaviour. The oldest open item, and a decision before it is an
  implementation. The expiry mismatch under Limits should be fixed
  either way; it is a few lines in the router, not a storage design.
2. More guides on both sides. The strict evaluation is done, but it trains on
   42 guides and tests on 58, so every interval stays wide and the drop
   cannot be split between fairness and sample size.
3. Bulge and non-NGG PAM support in the engine. Deferred, but it is what caps
   recall: 7.9% of CHANGE-seq positives and 56.0% of GUIDE-seq positives are
   reachable, and every recall figure above sits under that ceiling.
4. Before a production deployment: a builder image with GCC 12.3 or newer,
   and `vm.overcommit_memory=1` on the host. The reference and the warnings
   were reviewed; see "Delivery reference and deployment warnings" above.
5. Surface the accessibility track in the interface, as context rather than as
   a score.

For the latest dependency, backend reliability and verification details, see
[`YAKUP_RELIABILITY_REPORT.md`](YAKUP_RELIABILITY_REPORT.md).

## Yakup follow-up (2026-12-02)

The storage decision is Redis TTL-only for this chr22 prototype. Permanent
per-job audit history is outside the recorded scope. Polling/SSE recover
retained Celery results after submission claims expire, and resubmission reuses
completed results rather than recalculating them. An active STARTED task is
not republished after claim expiry. Fully expired jobs return 404 and may be
submitted anew. Current regression suite: 70 passing tests. Runtime Docker
builds now use the hash-pinned `requirements-runtime.lock`, and the engine
structurally removes duplicate hits after sorting. The native toy test passes.
See Round 2 in `YAKUP_RELIABILITY_REPORT.md` for current live verification and
remaining closeout steps; earlier open-storage notes describe the prior state.

The merged locked images also passed live toy acceptance on 2026-12-02:
five expected hits, scoring version 4, ONNX available, and explicit toy contigs.
Deleting the claim retained status/SSE/cached-result access; expiry of the
result returned 404 and allowed resubmission. Original reference volumes were
preserved and the temporary stack was stopped.
