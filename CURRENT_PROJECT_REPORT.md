# Current Project Report

> **Superseded in part.** This report describes the state at the end of
> Yakup's backend and scoring work, and it remains accurate about the engine,
> the API, the index and the MIT score. Three things in it are now out of
> date: CFD is implemented (see "Not yet implemented: CFD scoring" below),
> API tests exist, and two further scorers run on every hit.
> `CURRENT_PROJECT_REPORT2.md` covers the current state of the whole project.

## Status: end-to-end prototype validated

The CRISPR-Cas9 off-target search prototype is working across its complete
execution path. It has been built and validated with the synthetic toy genome:

```text
Client -> FastAPI -> Redis -> Celery worker -> C++/SeqAn3 engine -> scored JSON result
```

The final successful Docker test submitted guide `GAGTCCGAGCAGAAGAAGAA` with a
four-mismatch limit. The API returned a queued job, the worker completed it,
and the response correctly labelled the source as `assembly: "toy"` and
contained all five expected toy sites in 0.013 seconds.

## What each component does

| Component | Responsibility |
| --- | --- |
| FastAPI (`api/`) | Validates 20-nt guides, returns a job ID immediately, coalesces duplicate requests, exposes status and SSE endpoints. |
| Redis | Stores API job claims/status and acts as Celery's broker/result backend. |
| Celery worker (`worker/`) | Preloads one read-only genome index, executes scans in shared-memory threads, and adds scoring. |
| C++ engine (`engine/`) | Uses a SeqAn3 bidirectional FM-index to find 20-nt sites with 0--4 substitutions on both strands, then verifies PAMs. |
| Index builder | Converts a FASTA into `index.fm` and `genome.bin`; the index is stored in the Docker volume. |

## Search interpretation

The engine searches the supplied 20-nt protospacer without its PAM.

- `+` strand: the reference must have an `NGG` PAM immediately after the target.
- `-` strand: the forward reference has a corresponding `CCN` before the target;
  output is converted back into standard guide 5'->3' orientation.
- Coordinates are 0-based and half-open: `start=100000`, `end=100020` means the
  target occupies bases 100000 through 100019.
- `max_mismatch` accepts 0--4 substitutions. Insertions and deletions are not
  included in this Cas9 off-target model.

## Latest toy validation result

| Mismatches | Hits | Meaning |
| ---: | ---: | --- |
| 0 | 2 | Exact matching planted target sites, one on each strand. |
| 1 | 0 | No accepted one-mismatch toy site. |
| 2 | 1 | Valid off-target with a `CGG` PAM. |
| 3 | 1 | Valid off-target on the reverse strand with a `GGG` PAM. |
| 4 | 1 | Valid off-target included only at a four-mismatch search limit. |
| Total | 5 | Exactly matches the toy ground-truth test at `max_mismatch=4`. |

At `max_mismatch=3`, the same test correctly returns four sites. The test
intentionally excludes planted sites with invalid PAMs.

## Scores returned today

### Per-hit MIT score: `mit_score`

`mit_score` is the MIT/Hsu et al. (2013) relative predicted cleavage activity
for a single candidate site, from 0 to 100.

- Higher score = greater predicted off-target activity/risk.
- A perfect target match scores 100.
- Mismatches near the PAM-proximal end and clustered mismatches receive larger
  penalties.
- It is a research-ranking model, not a clinical safety verdict.

The validated four-mismatch toy run produced scores of 100.0 for each exact
site, 3.7095 for the two-mismatch off-target, 0.6247 for the three-mismatch
off-target, and 0.1105 for the four-mismatch off-target.

### Aggregate MIT guide specificity: `mit_guide_specificity`

This score aggregates non-exact hit risk into a 0--100 guide-level specificity
metric. Higher is more specific. Exact matches are excluded because they are
the intended target, not off-target risk.

The four-mismatch toy guide returned `95.7444`. At a three-mismatch limit it
returned `95.8458`; the small decline is expected after adding a fifth
off-target candidate. These values indicate little aggregate risk within this
deliberately small synthetic genome, but must not be compared directly with a
whole-human-genome result because the indexed search space is different.

### Not yet implemented: CFD scoring

CFD (Cutting Frequency Determination) is intentionally not approximated. It
needs a reviewed, versioned mismatch-and-PAM lookup table. This is the next
scoring task for Büşra.

## Running modes and assembly label

The result field `assembly` now comes from `CRISPR_ASSEMBLY`:

| Index used | Start worker with | Result label |
| --- | --- | --- |
| `toy.fa` | `CRISPR_ASSEMBLY=toy` | `toy` |
| hg38 chr22 FASTA | default, or `CRISPR_ASSEMBLY=GRCh38` | `GRCh38` |
| Full GRCh38 FASTA | `CRISPR_ASSEMBLY=GRCh38` | `GRCh38` |

## Verification completed

- C++20/SeqAn3 engine compiles successfully on CachyOS.
- Native toy test passes at mismatch limits 3 and 4.
- Input validation and repeated-search memory check pass.
- Python scoring regression tests pass.
- API health endpoint and schema validation pass.
- Worker task returns MIT-scored results against the compiled engine.
- Docker images build; Redis, API, and worker start successfully.
- Real Docker API requests completed successfully with the expected four-hit
  (`max_mismatch=3`) and five-hit (`max_mismatch=4`) scored toy results.
- The rebuilt worker honours `CRISPR_ASSEMBLY=toy`, so the response metadata is
  truthful for the synthetic index.
- Runtime requirements are version-pinned and passed `pip check`. The API
  framework pin is maintained on FastAPI 0.162.0 so its Starlette dependency is
  outside the previously audited vulnerable 0.38.x line.

## Dependency and deployment maintenance

All Python packages are maintained in root `requirements.txt`: API runtime,
worker runtime, native-extension build tooling, and test-only tools. All direct
runtime dependencies are exact version pins. `pip check` and
`pip-audit` found no broken requirements or known vulnerabilities for the API,
worker, or test requirement sets at the time of this report.

After changing `requirements.txt`, rebuild and recreate the affected container;
Docker does not apply a requirements-file change to an already running image:

```bash
docker compose build api
docker compose up -d --force-recreate api
curl -s http://localhost:8000/healthz
```

Expected health response: `{"status":"ok"}`.

## Limits and next work

- The toy index is only a functional test; it is not biologically meaningful.
- chr22 is the appropriate local real-genome validation target. Full GRCh38
  indexing needs more than 100 GB peak RAM, beyond the 16 GB local machine.
- Add CFD scores from a verified published lookup table.
- Add automated Redis/Celery API tests for coalescing, retry, SSE, and batch
  processing.
- Add persistent storage (PostgreSQL or MinIO) if completed jobs must survive
  Redis TTL expiration.
