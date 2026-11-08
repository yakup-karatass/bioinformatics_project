# Handover for Yakup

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
- `tests/test_api_jobs.py` adds 33 job-lifecycle tests for the async router.
  With the existing scoring tests the suite is 47 tests and runs in 0.25 s.

**One of your files was changed.** `api/app/routers/grna.py` carries a bug fix;
the reasoning is in "Changes inside your code" below. Nothing else of yours
was modified.

## What to run first

```bash
bash scripts/setup_cachyos.sh        # unchanged
python3 -m venv .venv-test
.venv-test/bin/pip install -r requirements-dev.txt
.venv-test/bin/pytest tests/ -q      # 47 passed
```

`requirements-dev.txt` is installed **on its own**, not together with
`requirements.txt`. The runtime file pins `onnxruntime` and `numpy` for the
worker's Python 3.11 image, and those pins have no wheels on a newer host
interpreter. The API tests need neither: `fakeredis` and a recording Celery
stub stand in for Redis and the broker, so the suite needs nothing running.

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
- 47 tests pass.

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
- **`SCORING_VERSION` is now 3.** Bump it whenever the scoring output changes
  shape or values, so cached results from an older build stay distinguishable.
- **Job ids are still content-addressed from `query + max_mismatch` only.**
  They do not include the index, the assembly label or the scoring version.
  Switching between the toy and chr22 indices therefore returns the previous
  index's cached result for the same guide. Flush Redis deliberately when
  swapping indices. This caught us during the toy acceptance run.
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
    "scoring_version": 3,
    "cfd_table_version": "nbt.3437-CFD",
    "model_available": true,
    "mit_guide_specificity": 99.1684
  },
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

1. **Persistent job storage (PostgreSQL or MinIO).** Carried over from your own
   list and still the largest gap. Results vanish with the Redis TTL, and the
   claim key and the result backend expire independently, so a finished job can
   read `QUEUED` again once its result has gone but its claim has not.
2. **Bulge and non-NGG PAM support in the engine.** This is the single biggest
   limit on the science, not on the code. The engine reaches 7.9% of
   CHANGE-seq positives and 56.0% of GUIDE-seq positives; everything else is a
   bulge, more than four substitutions, or a non-NGG PAM. Every recall number
   in the report is capped by this.
3. **Put the index and scoring version into the job id.** The current id is
   `sha256(query + max_mismatch)`, which silently serves a result computed
   against a different index.
4. **An SSE timeout.** `job_events` polls until the client disconnects. A job
   stuck in `QUEUED` holds the connection and a threadpool slot indefinitely.
5. **Give UCSC the same treatment as a first-class source if it is ever
   relied on.** It is a fallback today: the annotation release is NCBI
   RefSeq Select rather than Ensembl canonical, so exon boundaries can differ
   slightly between the two, and the page says so when it falls back.
6. **Pin the transitive dependency set**, by lockfile or by `pip freeze`, so a
   rebuild resolves what was tested. The kombu failure is the example.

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

- The model is trained on CHANGE-seq and tested on GUIDE-seq, and all 58 test
  guides also appear in training. It measures cross-assay generalisation, not
  generalisation to unseen guides.
- Model output probabilities are not calibrated: training is 47.5% positive
  and the test set is 6.6%. Use them to rank, not as probabilities.
- Resampling guides (`ml/compare_scorers.py`) settles what may be claimed:
  CFD and the model each beat MIT on AUROC with intervals excluding zero, and
  **neither beats the other** on either metric. Do not describe one as better
  than the other. The model's AUPRC interval is also the widest of the four,
  so it reaches CFD's central value less reliably across guides.
- Guide-level rankings from all three scorers correlate with the off-target
  burden GUIDE-seq measured (rho 0.55 to 0.67). The model's edge there is not
  claimed: the intervals overlap and all 58 guides are in its training data
  under another assay, which MIT and CFD had no equivalent access to.
- MIT, CFD and the model are research-ranking outputs, not clinical safety
  verdicts. The interface says so; keep it that way.
