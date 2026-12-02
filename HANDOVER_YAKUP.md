# Handover for Yakup

> **Reliability update (2026-11-26):** backend hardening is complete and the
> live toy pipeline has now passed using a separate Docker Compose project so
> existing genome-index volumes were preserved. The worker image compiled the
> native engine, loaded the ONNX model and returned the expected five toy hits.
> See [`YAKUP_RELIABILITY_REPORT.md`](YAKUP_RELIABILITY_REPORT.md) for the
> full result and remaining work.

## Round 2 (2026-12-01)

### What the result now says about its own scope

A guide with no hits used to be indistinguishable from a guide nobody looked
for, because the response said which assembly was configured but not which
part of it was in the index. The result now carries `index_id` and
`searched_contigs` (see "Result contract"), and the interface draws every
chromosome as a lane, fading the ones the index does not cover and saying in
words that they are blank for want of looking. On a chr22 index that is 23
faded lanes out of 24; before, they were simply empty, which reads as clean.

`searched_contigs` is a declaration by the operator (`CRISPR_INDEX_CONTIGS`),
not something the engine can prove, so it is `null` when nothing is declared
and the interface then says the scope is unknown rather than guessing. A
declaration contradicted by the hits is discarded.

### The response shape is now pinned to the scoring version

Adding those two fields broke the interface in a way worth recording, because
it is the failure mode the cache was always going to have. The fields went in,
`SCORING_VERSION` was not bumped, and a guide that had been searched earlier
came back from Redis in the old shape under the same job id:
`KeyError: 'index_id'` in the browser, with nothing failing on the server.

Two things came out of that:

- `tests/test_result_contract.py` writes out the exact key sets of a result --
  top level, the `scoring` block, and each hit -- and asserts `SCORING_VERSION`
  beside them, so the same change now fails the suite with a message naming
  the three files to edit. It stubs the compiled engine and onnxruntime, so it
  needs nothing beyond `requirements-dev.txt` and runs in about 0.3 s. A test
  also asserts that the API's default and the worker's have not drifted apart:
  the job id is hashed from the API's version, while the result carries the
  worker's.
- The version default was still `3` in `worker/tasks.py`, `api/app/config.py`
  and `docker-compose.yml`. Only a local `.env` was carrying the `4`, so a
  clean clone still had the bug. All three are now `4`. If you run with
  `CRISPR_SCORING_VERSION` unset, flush the old cache or set a new
  `CRISPR_INDEX_ID` once after pulling.

One assertion in your `tests/test_api_jobs.py` had to change with it:
`test_cache_identity_includes_reference_and_scorer` used a literal
`scoring_version=4` as "some other version", which would now equal the default
and make the assertion vacuous. It is relative to `settings.scoring_version`
now.

### The two job TTLs do not expire together

Raising this because it bears on the storage decision below, and because the
router is yours.

`job_ttl_s` and Celery's `result_expires` are both 24 hours, but they are
counted from different moments: the Redis claim key is written when the job is
submitted, and the result is written when the task finishes. The claim key
therefore always expires first, by the duration of the scan. `get_job` and
`job_events` both 404 on a missing claim key, so for that window a result that
is still in the result backend is unreachable and the guide has to be scanned
again.

Today the gap is seconds and the practical impact is small. It widens with
long scans and with the retry backoff. Two ways out, both in your code, which
is why this is a question and not a patch: refresh the claim key's TTL when
the task completes, or let `get_job` fall back to `AsyncResult` when the claim
key is gone. The second also makes a cached result survive the claim.

### Interface

The single-page interface gained the parts that make a shortlist usable rather
than a list to read one row at a time:

- **Batch scan.** Submits the top N candidates in one request and fills in the
  genome-wide columns for all of them, then re-ranks by measured MIT
  specificity rather than by the sequence rule.
- **Sortable columns.** Every column sorts, because the three scorers disagree
  and which guide looks safest depends on which one is trusted. Guides that
  were never scanned, and guides whose scan failed, sink to the bottom of a
  scan column either way round instead of pretending to be best or worst, and
  the two are shown differently: unscanned and failed both read as `--`, but a
  failure is reported in the summary line.
- The summary line states the ranking it is actually showing. It used to say
  "ranked by MIT specificity" and keep saying so after a column header was
  clicked, which asserted an order the table no longer had.
- **CSV export** of the off-target table for the selected guide.
- The attention chart marks the positions that are mismatched in at least one
  of that guide's off-target sites, shaded by how many, and its caption is
  generated from the result instead of asserting PAM-proximal weighting that a
  single guide may not show.

### Also in this window

- The evaluation was repeated with the test set's guides withheld from
  training, and two claims were withdrawn. Both splits are in section 5 of
  `ML_PIPELINE_REPORT.md`; the constraints at the end of this document quote
  the strict one.
- `httpx2` and `pip-audit` were moved out of the runtime manifest, and
  `scripts/setup_cachyos.sh` now installs `requirements-dev.txt` and runs
  `pytest`. Both are described under "Changes inside your code".
- The gene lookup falls back to UCSC when Ensembl cannot be reached; see the
  design endpoint section for the coordinate hazard it carries.

### Waiting on you

These need your judgement or your half of the work. The list under
"Recommended next work" still stands; this is what is actually blocked.

1. **Job history: Redis TTL only, or durable storage?** This is the one item
   where each of us has been waiting for the other. For a prototype that
   re-derives any result on demand, TTL-only is defensible and the cheapest
   honest answer; it stops being defensible the moment the project has to show
   what a given guide was told three weeks ago. If the course requires an
   audit trail, that decides it. Whatever we choose, it should be written down
   as a decision rather than left as a default.
2. **The TTL asymmetry above** -- refresh the claim on completion, or fall back
   to `AsyncResult` in `get_job`. Your call, your file.
3. **Transitive dependency lockfile.** Direct requirements are pinned; the
   transitive set is not. The kombu 5.7.0 incident is the argument for doing
   it, and a hash-pinned lockfile is the usual answer.
4. **`std::unique` after the sort in `Engine::search`.** Insurance, not a bug
   report: 39 hits and 39 distinct `(chrom, start, strand)` triples across the
   ten top HBB candidates at four mismatches. Worth making structural because
   the toy ground-truth test compares hits as a set and cannot catch a
   regression here.
5. **The two committed ONNX files.** Keep them in Git, or build them in the
   image? Keeping them means a fresh clone works; building them means the
   checkpoint they come from has to be in Git too, and it is not.
6. **Bulge and non-NGG PAM support.** Deferred, but every recall figure in the
   reports sits under the ceiling it sets: 7.9% of CHANGE-seq positives and
   56.0% of GUIDE-seq positives. Is it in scope for the deliverable, or is it
   stated as a limitation and left?
7. **GCC 12.3+ builder base and `vm.overcommit_memory=1`.** Reviewed and
   recorded in `CURRENT_PROJECT_REPORT2.md`; I have treated both as production
   deployment work rather than now. Confirm that is what you want.
8. **A larger independent held-out guide set.** The strongest remaining
   weakness in the model evidence is that the strict split leaves few guides.
   It needs data we do not have yet, so it is a scope question before it is a
   work item.
9. **Merge.** `busra` is ready for review. My side of the UI check on
   Windows/WSL is done: gene lookup, candidate table, batch scan, status,
   off-target table, chromosome map and CSV export were all exercised against
   the chr22 index.

## Current state

Büşra's scoring, model and interface portion is complete in branch `busra`:

- CFD (Doench et al. 2016) is returned alongside MIT for every hit, from a
  versioned lookup table (`worker/cfd_table.json`, `nbt.3437-CFD`) extracted
  from CRISPOR's reference implementation rather than approximated.
- A CNN-BiLSTM model with additive attention was trained on the CRISPR-Bulge
  release and is now served in the worker as ONNX. Every hit carries
  `model_score` and the 20 per-position `attention` weights behind it.
- A chromatin accessibility analysis (two ENCODE ATAC-seq tracks) was run and
  evaluated. It is documented but deliberately **not** wired into scoring; see
  "What was tried and rejected".
- `POST /api/v1/grna/design` turns a gene symbol into candidate guides via
  Ensembl, so the tool starts from a gene rather than from a 20-nt string.
- A single-page interface is served from the API at `/`, using IGV.js.
- `ml/compare_scorers.py` puts confidence intervals on every AUPRC and AUROC
  figure, resampling guides rather than rows, and measures how far the three
  scorers agree. Two claims in the earlier report did not survive it.
- The evaluation was then repeated with the test set's guides withheld from
  training (`ml/prepare_data.py --exclude-test-guides`, results in
  `ml/models_strict/`). The model's parity with CFD does not survive it; its
  margin over MIT on AUROC does. Section 5 of `ML_PIPELINE_REPORT.md` has
  both splits side by side.
- API job tests cover retries, duplicate requests, reference-aware cache IDs,
  readiness and bounded SSE. With the scoring tests and the result-contract
  tests the suite has 66 passing tests.

The backend changes and regression tests are listed in "Changes inside your
code" below. `HANDOVER_BUSRA.md` explains what Büşra should verify next.

## What to run first

```bash
bash scripts/setup_cachyos.sh        # unchanged
python3 -m venv .venv-test
.venv-test/bin/pip install -r requirements-dev.txt
.venv-test/bin/pytest tests/ -q      # 66 passed
```

`requirements-dev.txt` is installed **on its own**, not together with
`requirements.txt`. It includes `httpx2` for the pinned Starlette test client.
The API tests need no services running: `fakeredis` and a recording Celery
stub stand in for Redis and the broker.

To serve the model, the ONNX graph has to exist before the worker image is
built. It is committed, so a fresh clone works; regenerate it only after
retraining:

```bash
~/mlenv/bin/pip install onnx onnxscript onnxruntime
~/mlenv/bin/python ml/export_onnx.py     # -> worker/offtarget.onnx (+ .data)
```

Validated locally on WSL2 + Docker Desktop:

- `pip check` is clean in both the API and the worker image.
- The documented toy acceptance run reproduces exactly: `assembly: "toy"`,
  `n_hits: 5`, mismatch counts `2, 0, 1, 1, 1`, with `model_available: true`.
- A chr22 search returns the same hits as before the scoring changes, with the
  new fields added and none removed.
- The ONNX export agrees with PyTorch to 3.0e-07 on the score and 8.9e-08 on
  the attention weights; the export script deletes its own output and exits
  non-zero above 1e-5, so a graph that disagrees with the model cannot reach
  the worker.
- 66 tests pass; see the reliability report for the live result and
  verification boundaries. The 51 recorded there were the count at the time of
  that run.

## Changes inside your code

### `api/app/routers/grna.py` -- claim key released on a failed publish

`_submit` wrote the Redis claim key before `send_task`. When the publish
raised, the key survived for the full 24-hour TTL with no task behind it.
Every later submission of the same guide then took the `claimed = False`
branch, `AsyncResult` reported `PENDING` for a task that was never created,
and the job read `QUEUED` forever.

This was not hypothetical. A clean rebuild pulled kombu 5.7.0, which requires
redis-py >= 6.1.0 against the pinned 5.0.8, so `send_task` raised
`VersionMismatch` on every call. Jobs submitted during that window stayed
`QUEUED` until Redis databases 1 and 2 were flushed by hand.

The publish is now wrapped, the key is deleted on failure, and the request
answers 503 instead of appearing to have been accepted. The
resubmit-on-`FAILED` recursion is also bounded: two callers can both observe
`FAILED`, both clear the claim, and chase each other.

`tests/test_api_jobs.py::test_claim_key_is_released_when_publishing_fails`
reproduces the original bug in 0.3 s and fails without the fix.

### `requirements.txt` -- `kombu==5.5.4` pinned

`celery[redis]==5.4.0` bounds kombu only at `<6.0`, so a rebuild months later
resolves a different transport library than the one that was tested. This is
the direct cause of the failure above. Worth a look across the other
transitive dependencies for the same pattern.

### `docker-compose.yml` -- the page is mounted into the API container

```yaml
    volumes:
      - ./api/app/static:/srv/app/static:ro
```

The page is still `COPY`ed into the image, so nothing depends on the mount and
a built image is self-contained. Without it, every text change in the
interface needed a full API rebuild, and a stale page is served silently --
which cost an hour before it was noticed.

### `scripts/setup_cachyos.sh` -- the final validation step

The script installed only `requirements.txt` into `.venv` and ended with
`python -m unittest discover -s tests -v`. Once the API tests were added,
`tests/` held a module that imports pytest at import time, so discovery
raised `ImportError`, unittest exited non-zero, and `set -euo pipefail`
killed the script at its last step -- which is to say that "what to run
first" failed on a fresh checkout. Reproduced by blocking pytest from a run:
exit code 1.

It now installs `requirements-dev.txt` as well and runs the suite with
pytest, which is what the suite is written for. Installing both manifests
together is safe there because that venv is Python 3.11, the same interpreter
the images use, and the four shared packages are pinned identically. The fix
has not been run on CachyOS; it needs your clean-machine run to be confirmed.

### `requirements.txt` -- test tooling moved out of the images

`httpx2` and `pip-audit` were in the runtime manifest. Neither is imported at
runtime -- `httpx2` is what the pinned Starlette `TestClient` needs, and
`pip-audit` is an auditing tool -- so both were shipping inside the API and
worker images. They are now in `requirements-dev.txt`. The audit still covers
the runtime file from there:

```bash
.venv-test/bin/pip-audit -r requirements.txt
```

The header of `requirements.txt` also still said it covered tests, which is
the same confusion that had broken `setup_cachyos.sh`.

## Operational details that are easy to miss

Everything in the previous handover still applies. In addition:

- **Two generated files are committed**, against the rule in the safe-change
  checklist: `worker/offtarget.onnx` (11 KB) and `worker/offtarget.onnx.data`
  (273 KB), the exported model graph and its weights. They are committed
  deliberately, because `COPY worker/` is how the model reaches the image and
  a checkout without them produces a worker that silently serves only MIT and
  CFD. Both are needed; the graph alone will not load. If you would rather
  they were built rather than stored, the build step is one command and the
  checkpoint they come from (`ml/models/offtarget.pt`) is itself not in Git.
- **The model never takes the worker down.** A missing or unreadable ONNX file
  logs a warning and the worker keeps serving MIT and CFD;
  `scoring.model_available` in the response says which happened. Check for
  `model loaded:` in the worker log.
- **`SCORING_VERSION` is now 4.** Bump it whenever the scoring output changes
  shape or values, so cached results from an older build stay distinguishable.
  Version 4 is the shape that carries `index_id` and `searched_contigs`. This
  is no longer left to memory: `tests/test_result_contract.py` writes out the
  key sets of a result and asserts the version alongside them, so changing the
  response without bumping the version fails the suite. The default now agrees
  in `worker/tasks.py`, `api/app/config.py` and `docker-compose.yml`, and a
  test asserts that the API's default and the worker's have not drifted
  apart -- the job id is hashed from the API's, while the result carries the
  worker's.
- **Job IDs include cache namespace settings now.** They hash query,
  mismatch-limit, `CRISPR_ASSEMBLY`, `CRISPR_INDEX_ID` and
  `CRISPR_SCORING_VERSION`. Change `CRISPR_INDEX_ID` whenever the contents of
  the mounted index volume change, and recreate API and worker together.
  These values separate cached jobs; the index builder still controls which
  reference is actually searched.
- **The index builder overwrites the volume.** `genome.bin` and `index.fm` are
  fixed names, so a toy build destroys a chr22 index. Back the two files up
  first:

  ```bash
  docker run --rm -v bioinformatics_project_genome_index:/data/index:ro \
    -v "$HOME/index_backup":/backup alpine cp -r /data/index/. /backup/
  ```

- **`ml/data/`, `ml/encode/` and `.venv-test/` are ignored.** The npz files are
  regenerable; the bigWig tracks are about 1 GB each.

## Result contract

The shape from the previous handover is unchanged and nothing was removed.
Added fields:

```json
{
  "scoring": {
    "models": [
      "MIT (Hsu et al. 2013)",
      "CFD (Doench et al. 2016)",
      "CNN-BiLSTM+attention (this project)"
    ],
    "scoring_version": 4,
    "cfd_table_version": "nbt.3437-CFD",
    "model_available": true,
    "mit_guide_specificity": 99.1684
  },
  "index_id": "chr22",
  "searched_contigs": ["22"],
  "hits": [{
    "target": "...", "mismatches": 2,
    "mit_score": 3.7095,
    "cfd_score": 0.6247,
    "alignment": "||X|||||||||||||X|||",
    "model_score": 0.4725,
    "attention": [0.019, "... 20 values ..."]
  }]
}
```

- `scoring.models` replaces the single `scoring.model` string. The third entry
  is present only when the model loaded, and it is labelled `(this project)`
  on purpose: MIT and CFD are published, independently validated methods and
  ours is not. Three unlabelled numbers side by side would read as three
  literature scores.
- `model_score` and `attention` are absent from every hit when the model is
  unavailable. Treat them as optional.
- `index_id` echoes `CRISPR_INDEX_ID`. `searched_contigs` lists what the index
  covers, from `CRISPR_INDEX_CONTIGS`, normalised to Ensembl naming (`22`, not
  `chr22`); it is `null` when nothing is declared. The interface uses it to
  fade chromosomes that were never searched, so that an empty lane is not read
  as a clean one. A declaration contradicted by the hits is discarded.
- `mit_score` is 0--100, `cfd_score` and `model_score` are 0--1. For all three,
  higher means higher predicted off-target activity.
- `alignment` is `|` for a match and `X` for a mismatch, in guide 5'->3'
  orientation like `target`.

### New endpoint: `POST /api/v1/grna/design`

```json
{"gene": "HBB", "include_introns": false}
```

Resolves a gene symbol through the Ensembl REST API, takes the MANE Select
transcript, and returns every NGG-PAM 20-mer in its exons with GC content,
position within the transcript, a rule-based filter score and warnings. HBB
returns 121 candidates.

The response carries `source`, naming the service that answered: Ensembl
first, UCSC if Ensembl cannot be reached. Ensembl returned 503 twice during
development, and without a second source the tool cannot resolve a gene at
all. Both paths return the same locus and the same 121 candidates for HBB
with identical cut sites.

**If you touch `guide_design.py`, the coordinate conversion is the hazard.**
UCSC track records are half-open -- 0-based start, 1-based end -- where
Ensembl is 1-based inclusive. An off-by-one there shifts every guide by a base
and nothing fails: the output still looks like a guide list. The conversion is
therefore done once, in `ucsc_lookup_gene` and `ucsc_fetch_sequences`, and the
rest of the module only ever sees Ensembl's convention. It is checked against
a known value rather than for internal consistency alone: HBB's three exons
sum to 628 bp, the length of NM_000518.5. `--source UCSC` and
`--source Ensembl` force either path for comparison.

Other notes: Ensembl exon sequences are fetched in one batched
`POST /sequence/region/human` per 50 regions, because CFTR's 27 exons as
separate requests timed out; UCSC has no batch endpoint, so one span covering
every window is fetched and sliced locally, which is one request for CFTR
instead of 27. Responses from both are cached on disk (`ENSEMBL_CACHE_DIR`)
and retried with exponential backoff. `gene_fraction` is measured against the
canonical transcript, not the gene record: against the gene record HBB read
60% because the record is 3,931 bp against a 1,607 bp transcript.

The rule-based score is a sequence filter only. It says nothing about where
else in the genome a guide binds, which is why the interface offers a batch
scan.

## What was tried and rejected

Two negative results, recorded so nobody repeats them. Both are in
`ML_PIPELINE_REPORT.md` with the numbers.

**Chromatin accessibility does not improve ranking.** The association with
real off-target activity is solid: 1.26x at GUIDE-seq positives,
p = 3.1e-09, with an in-vitro null control (CHANGE-seq shows nothing, as naked
DNA should) and confined to weak-binding sites as the literature predicts.
But combining it with any sequence score, cross-validated by guide, did not
improve AUPRC. Adding an interaction term did raise AUPRC, and the fitted
coefficient then contradicted the hypothesis that motivated it -- so the gain
is extra flexibility, not the chromatin mechanism. It is documented, not
shipped.

**Serving PyTorch directly.** About 2 GB in an image that is rebuilt
constantly, against roughly 50 MB for onnxruntime plus a 284 KB model.

## Recommended next work

1. Decide whether to keep Redis TTL-only job history or implement durable
   storage for audit/restart requirements. This is the one item where each of
   us is waiting for the other; it needs a decision before it needs code.
2. Bulge and non-NGG PAM support in the engine. Deferred as future work, and
   the reason to keep it visible is the size of what it costs: the engine
   reaches 7.9% of CHANGE-seq positives and 56.0% of GUIDE-seq positives, so
   every recall figure in the reports sits under that ceiling.
3. The reference scope and the GCC/Redis warnings are reviewed and recorded
   in `CURRENT_PROJECT_REPORT2.md`. Two things are left for a production
   deployment rather than now: a builder base with GCC 12.3 or newer -- the
   current `python:3.11-bookworm` ships 12.2, which SeqAn3 warns about -- and
   `vm.overcommit_memory=1` on the host.
4. For stronger model evidence, rerun evaluation with test guides excluded
   from training and expand the independent held-out guide set.
5. Consider dependency lockfiles for the full transitive package set; direct
   requirements are pinned, but transitive resolution is not fully locked.
6. Treat a richer UCSC annotation path as future work unless it becomes an
   explicit deliverable requirement.
7. Consider a `std::unique` after the existing sort in `Engine::search`. This
   is insurance, not a bug report: across the ten top HBB candidates at four
   mismatches on chr22 there were 39 hits and 39 distinct (chrom, start,
   strand) triples, so nothing duplicates today. It is worth making
   structural because the toy ground-truth test cannot catch a regression
   here -- it compares hits as a set, so a repeated site still matches -- and
   a duplicate would inflate `n_hits`, `hits_by_mismatch` and
   `mit_guide_specificity` at once.

When Büşra completes her Windows/WSL UI check and any agreed storage work, she
should commit and push those updates to `busra`. Yakup will review and bring
the accepted changes into `yakup` before continuing development.

## Safe change checklist

Unchanged from your handover, plus:

6. Run `.venv-test/bin/pytest tests/ -q` before pushing; it needs no services.
7. After retraining, re-export the ONNX graph and rebuild the worker. The
   export verifies itself against PyTorch and refuses to write a graph that
   disagrees, but nothing checks that a committed `.onnx` matches the current
   checkpoint.
8. Keep `worker/encoding.py` as the single encoder definition. Training and
   serving both import it; a divergence here would be silent and would corrupt
   every model score without failing anything.

## Important constraints

Unchanged from your handover, plus:

- The headline split trains on CHANGE-seq and tests on GUIDE-seq with all 58
  test guides present in both, so it measures cross-assay generalisation
  rather than generalisation to unseen guides. The strict split in
  `ml/data_strict` withholds them; quote that one whenever the model is
  compared against MIT or CFD.
- Model output probabilities are not calibrated: training is 47.5% positive
  and the test set is 6.6%. Use them to rank, not as probabilities.
- Resampling guides (`ml/compare_scorers.py`) settles what may be claimed:
  **the model and CFD each beat MIT on AUROC** with intervals excluding zero,
  on both splits, and **neither beats the other** on either metric. On the
  strict split the model's AUPRC is 0.3733 against MIT's 0.3735 and CFD's
  0.4331, and the AUROC difference against CFD is +0.0152 (p = 0.357). Do not
  describe the model as matching CFD.
- Guide-level rankings from all three scorers correlate with the off-target
  burden GUIDE-seq measured. The model goes from the best of the three
  (+0.666) to the worst (+0.518) when the shared guides are withheld, while
  MIT (+0.622) and CFD (+0.564) do not move, because nothing about them
  changed. The intervals overlap, so no ordering is established -- but a
  reversal that size, from a change touching only the model, is what training
  on the test set's guides looks like.
- MIT, CFD and the model are research-ranking outputs, not clinical safety
  verdicts. The interface says so; keep it that way.

## Yakup response to Round 2 (2026-12-02)

1. Redis TTL-only is the prototype storage policy. No repository requirement
   asks for permanent per-job history; revisit only if the course rubric does.
2. The expiry gap is fixed by consulting retained Celery results for GET/SSE
   and reusing completed results on resubmission; expired claims do not make
   retained results inaccessible. Unknown/PENDING alone is not evidence of
   loss while a claim still exists.
3. The Python 3.11 runtime transitive set is hash-pinned in
   `requirements-runtime.lock`; Docker/setup install it with hash verification.
   Dev and ML environments are optional and separately pinned at the direct
   dependency level.
4. Added the sorted engine `std::unique` guard and native duplicate assertion;
   native ground-truth and repeated-scan validation pass.
5. Keep exported ONNX artifacts in Git, together with weights/provenance.
6. Bulges/non-NGG PAM support stays outside the chr22 prototype scope.
7. GCC base upgrade and Redis host tuning remain production deployment work.
8. A larger independent dataset is future research work; the strict evaluation
   already done is the comparison to quote.
9. `origin/busra` through `349414a` is merged into local `yakup`.

The current automated suite has 70 passing tests. Refer to the Round 2 section
of `YAKUP_RELIABILITY_REPORT.md` for the live test outcome and release closeout.
