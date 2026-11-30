# Scoring and Machine Learning Report

## Status: CFD and the model in production, evaluated with confidence intervals

The scoring layer returns MIT, CFD and a trained CNN-BiLSTM score for every
hit, all three served from the worker. A training pipeline, a chromatin
accessibility analysis, and a resampling study of how far the three scorers
can be told apart have been built and evaluated against published baselines.

```text
CRISPR-Bulge CSVs -> reachable-subset filter -> 20x16 encoding -> CNN-BiLSTM
                                             -> MIT / CFD baselines
                                             -> ENCODE accessibility join
```

## 1. CFD scoring (`worker/scoring.py`, `worker/cfd_table.json`)

CFD (Cutting Frequency Determination, Doench et al. 2016) weights each
mismatch by its identity -- the RNA:DNA pair -- as well as its position, which
is the information the MIT score discards.

The lookup tables were taken from the reference implementation in
`maximilianh/crisporWebsite/CFD_Scoring` (240 mismatch weights, 12 types x 20
positions, plus 16 PAM weights) and are stored as a versioned data file rather
than inlined, so the API response can state which table produced a score.

**Verification.** The implementation was compared against a faithful port of
CRISPOR's `cfd-score-calculator.py` on 50,000 random guide/target/PAM triples.
Maximum deviation was 5e-7, which is the rounding tolerance. Unit tests pin
absolute values for three toy-genome off-targets.

The existing MIT implementation was verified the same way against CRISPOR's
`calcHitScore` on 20,000 random targets (maximum deviation 5e-5) and its
weight table matches Hsu et al. (2013) exactly.

**Note on scope.** The engine accepts only NGG PAMs, so the CFD PAM term is
always 1.0 in production. CFD's contribution here comes entirely from mismatch
identity.

Each hit now also carries an `alignment` string (`|` match, `X` mismatch) and
the response records `scoring_version` and `cfd_table_version`.

## 2. Training data (`ml/prepare_data.py`, `ml/inspect_data.py`, `ml/reachability.py`)

Source: the CRISPR-Bulge release (Yaish & Orenstein 2024), which reprocessed
the CHANGE-seq study's raw data into aligned, machine-learning-ready CSVs.

| Dataset | Rows | Unique sgRNAs | Real off-targets (reads > 0) |
| --- | ---: | ---: | ---: |
| CHANGE-seq (in vitro) | 4,936,278 | 110 | 202,040 |
| GUIDE-seq (in cellula) | 2,120,340 | 58 | 1,520 |

The files contain every candidate site found by a search to edit distance 6,
not only the validated off-targets, and they carry no `label` column -- the
label is derived from the read count.

### Reachable subset

Rows the engine cannot produce were removed: bulges, more than four
substitutions, and non-NGG PAMs. This keeps training and production on the same
distribution. The cost is large and belongs in any discussion of recall:

| | CHANGE-seq | GUIDE-seq |
| --- | ---: | ---: |
| Positives with no bulge | 88.3% | 79.5% |
| ... and <= 4 mismatches | 9.4% | 62.7% |
| ... and NGG PAM (engine reach) | **7.9%** | **56.0%** |

The gap between the two assays is itself informative: in a tube, Cas9 cleaves
many distant sites, while in cells most real off-targets are close matches.
Both chromatin suppression in cells and CHANGE-seq's higher sensitivity
plausibly contribute.

### Splits

| Split | Source | Rows | Positives | sgRNAs |
| --- | --- | ---: | ---: | ---: |
| train | CHANGE-seq | 26,725 | 12,701 (47.5%) | 88 |
| val | CHANGE-seq | 7,350 | 3,253 (44.3%) | 22 |
| test | GUIDE-seq | 12,971 | 851 (6.6%) | 58 |

Train and validation are split **by sgRNA**, never by row, so no guide appears
in both. The test set is a different assay entirely.

**Known caveat:** all 58 GUIDE-seq guides also appear in CHANGE-seq. The test
therefore measures cross-assay generalisation, not generalisation to unseen
guides. A stricter split is possible by excluding the shared guides from
training.

**Distribution shift:** training is 47.5% positive and test is 6.6%. AUPRC is
rank-based so the comparison stays valid, but the model's output probabilities
are not calibrated for the test distribution.

## 3. Model (`ml/model.py`, `ml/train_model.py`)

Each candidate site is encoded as a 20x16 matrix: one position per spacer
base, and at each position a one-hot over the sixteen (guide base, target
base) pairs. Diagonal pairs are matches; the rest carry mismatch identity. The
PAM is not encoded because it is constant after the NGG filter.

Architecture (68,929 parameters, deliberately small for a 27k-row training
set):

- two 1D convolutions, which read local context -- adjacent mismatches are not
  equivalent to isolated ones, the effect MIT approximates with a hand-written
  clustering term;
- a bidirectional LSTM, carrying information along the spacer in both
  directions;
- additive attention over positions, which both pools the sequence and gives
  the only inspectable view of what the model uses.

Training: Adam, BCE loss, early stopping on validation AUPRC. Best epoch 7,
38 seconds on CPU.

### Results on the GUIDE-seq test set

Accuracy is deliberately not reported: at 6.6% positives, a model that answers
"no off-target" every time scores 93.4%.

| Scorer | AUPRC | AUROC |
| --- | ---: | ---: |
| Mismatch count alone | 0.2707 | 0.7087 |
| MIT (Hsu et al. 2013) | 0.3735 | 0.8081 |
| CFD (Doench et al. 2016) | **0.4331** | 0.8709 |
| CNN-BiLSTM + attention | 0.4310 | **0.9013** |

These point estimates put CFD marginally ahead on AUPRC and the model ahead
on AUROC. **Neither ordering survives a confidence interval**; section 5 gives
the resampling. The two metrics differ because AUROC counts all pairs while
AUPRC weights the top of the ranking, which is the part that matters for guide
selection.

### Attention recovers the seed region

Mean attention rises almost monotonically from position 1 (0.0199) to position
19 (0.0649), with a dip at position 20 (0.0583). The 3' half carries 1.45x the
weight of the 5' half.

The learned profile agrees with the independently measured MIT position
penalties at **Spearman r = 0.892 (p = 1.2e-07)**, including the dip at
position 20, which MIT also shows (0.583 against 0.804 at position 18).

**Control.** Retraining with permuted training labels (`--shuffle-labels`)
collapses the profile: the 3'/5' ratio drops to 1.00x and the correlation with
MIT to r = -0.021 (p = 0.93), while test AUPRC falls to 0.0899. The rising
profile is therefore learned from the data, not an artefact of the LSTM's
positional bias.

(The shuffled model still scores 1.4x chance, a small residual attributable to
batch-norm statistics and the marginal distribution.)

## 4. Chromatin accessibility (`ml/encode_setup.py`, `ml/add_accessibility.py`)

Two ENCODE ATAC-seq tracks (GRCh38, fold change over control) were joined onto
each site as the mean signal over the site +/- 250 bp, log1p-transformed.

| Track | Cell type |
| --- | --- |
| ENCFF978UJN | naive thymus-derived CD4+ alpha-beta T cell |
| ENCFF093FUQ | **activated** naive CD4+ alpha-beta T cell |

CHANGE-seq and GUIDE-seq used activated primary T cells, so the second track
is the closer match; the pair isolates activation as the only variable.

### Is accessibility higher at real off-targets?

| | naive | activated |
| --- | --- | --- |
| CHANGE-seq (in vitro) | 0.94x, p = 1.0 | 0.93x, p = 1.0 |
| GUIDE-seq (in cellula) | 1.18x, p = 9.8e-06 | **1.26x, p = 3.1e-09** |

The in-vitro row is the control: naked DNA has no chromatin, and no
association appears in either track. In cells the association is clear, and it
strengthens with the better-matched cell state -- which is itself evidence the
effect is real rather than an artefact, since an artefact would be indifferent
to cell type.

### Stratified by mismatch burden (activated track)

EGOLD reports that chromatin matters more where the guide binds weakly. Tested
directly:

| Mismatches | Rows | Positives | Ratio | p |
| ---: | ---: | ---: | ---: | --- |
| 2 | 74 | 51 | 0.87x | 0.59 |
| 3 | 1,110 | 292 | 1.27x | 0.015 |
| 4 | 11,722 | 444 | 1.27x | 1.7e-05 |

No effect where binding is strong, a consistent effect where it is weak. The
prediction holds.

### But it does not convert into predictive power

Combining accessibility with each sequence score, cross-validated across
GUIDE-seq guides so every prediction comes from a model that never saw that
guide:

| Scorer | Alone | + accessibility (linear) | + interaction term |
| --- | ---: | ---: | ---: |
| CFD | 0.4331 | 0.4251 (-0.0080) | 0.4563 (+0.0232) |
| MIT | 0.3735 | 0.3685 (-0.0050) | -- |
| CNN-BiLSTM | 0.4310 | 0.4011 (-0.0298) | 0.4598 (+0.0288) |

A plain additive combiner cannot express "matters at 3-4 mismatches, not at
2", so an interaction term (accessibility x weak-binding indicator) was added.
AUPRC then rose for both scorers.

**The fitted coefficients argue against reading that as success.** For CFD:
score +4.104, accessibility +2.556, interaction **-2.270**. The effective
accessibility weight is therefore 2.556 at two mismatches and 0.286 at three
or four -- the opposite of the hypothesis that motivated the term, and the
opposite of the stratified association above.

The honest reading: the gain comes from giving the combiner more flexibility,
not from the chromatin mechanism. Likely the few high-risk two-mismatch sites,
which sit at the top of the ranking where AUPRC is most sensitive, drive it.

## 5. How far can the three scorers be told apart? (`ml/compare_scorers.py`)

The AUPRC figures above differ by 0.002 between CFD and the model. Reported
on their own they invite the reader to believe an ordering the data does not
support, so they were resampled.

**The resampling unit is the guide, never the row.** The 12,971 test sites
belong to 58 guides, and sites under one guide are not independent
observations: they share a spacer, and a promiscuous guide contributes many
correlated positives. Resampling rows would treat 12,971 dependent sites as
independent and produce intervals several times too narrow. 2,000 draws.

### Neither metric separates the model from CFD

| Scorer | AUPRC | 95% CI | AUROC | 95% CI |
| --- | ---: | --- | ---: | --- |
| Mismatch count | 0.2707 | [0.2414, 0.3120] | 0.7087 | [0.6869, 0.7475] |
| MIT | 0.3735 | [0.3375, 0.4390] | 0.8081 | [0.7855, 0.8575] |
| CFD | 0.4331 | [0.3717, 0.4965] | 0.8709 | [0.8499, 0.8888] |
| CNN-BiLSTM | 0.4310 | [0.3207, 0.5784] | 0.9013 | [0.8728, 0.9273] |

Paired differences, positive favouring the first scorer:

| Comparison | Metric | Difference | 95% CI | p |
| --- | --- | ---: | --- | ---: |
| model - CFD | AUPRC | +0.0138 | [-0.1259, +0.1420] | 0.954 |
| model - MIT | AUPRC | +0.0688 | [-0.0720, +0.1932] | 0.409 |
| CFD - MIT | AUPRC | +0.0549 | [-0.0392, +0.1180] | 0.215 |
| model - CFD | AUROC | +0.0310 | [-0.0011, +0.0613] | 0.066 |
| **model - MIT** | AUROC | **+0.0899** | **[+0.0487, +0.1198]** | **< 0.001** |
| **CFD - MIT** | AUROC | **+0.0589** | **[+0.0087, +0.0874]** | **0.023** |

What can be claimed: **both CFD and the model beat MIT on AUROC**, and that
holds up. What cannot: any ordering between CFD and the model, on either
metric. The AUROC difference between them comes closest (p = 0.066) and still
includes zero.

No AUPRC comparison reaches significance at all, including CFD against MIT,
whose point estimates differ by 0.055. AUPRC on 851 positives spread over 58
guides is simply not a precise measurement here.

Two details worth recording:

- The model - CFD AUPRC difference is +0.0138 on average across resamples
  while the full-sample estimate is -0.0021. A difference that changes sign
  between the sample and its resamples is not a difference.
- The model's AUPRC interval is the widest of the four, [0.3207, 0.5784]
  against CFD's [0.3717, 0.4965]. It reaches the same central value less
  reliably: its performance depends more on which guides it is asked about.
  For a tool meant to be trusted on an arbitrary guide, that is a real cost
  and it is invisible in the point estimate.

### Agreement when ranking guides

Choosing a guide, not scoring a site, is the decision the tool supports. Each
guide was reduced to the three measures the interface shows -- MIT guide
specificity, worst CFD across its off-target sites, worst model score -- and
the resulting risk orderings compared across all 58 guides.

| Pair | Spearman rho | 95% CI |
| --- | ---: | --- |
| MIT vs CFD | +0.652 | [+0.434, +0.797] |
| MIT vs model | +0.536 | [+0.321, +0.691] |
| CFD vs model | +0.520 | [+0.297, +0.701] |

Moderate agreement, and every interval excludes zero. This **corrects** the
ten-guide HBB illustration in `CURRENT_PROJECT_REPORT2.md`, which gave 0.33 to
0.55 and suggested the three scorers largely disagree. They agree more than
that; ten guides from one gene was too small a sample to say.

They still diverge at the extremes, which is where a user actually looks:

| Riskiest k | Agreed by all three | Distinct guides named (of 3k picks) |
| ---: | ---: | --- |
| 3 | 1 | 7 of 9 |
| 5 | 1 | 11 of 15 |
| 10 | 3 | 21 of 30 |

Moderate rank correlation with disagreement at the top is exactly the regime
in which showing one number would mislead, and it is why every column in the
interface sorts.

### Do the rankings track what was measured?

Agreement between scorers says nothing about whether any of them is right.
Each guide-level risk measure was correlated with what GUIDE-seq actually
found for that guide: the number of validated off-target sites, and the total
read burden.

| Risk measure | vs positives | 95% CI | vs log reads | 95% CI |
| --- | ---: | --- | ---: | --- |
| MIT specificity | +0.622 | [+0.448, +0.751] | +0.607 | [+0.409, +0.751] |
| Worst CFD | +0.564 | [+0.352, +0.734] | +0.547 | [+0.324, +0.713] |
| Worst model | +0.666 | [+0.483, +0.799] | +0.653 | [+0.467, +0.792] |

All three track the measured burden, strongly and significantly. This is the
first direct evidence that ranking guides the way the interface ranks them
corresponds to something real, rather than only to a published formula.

The model has the highest correlation, and that should not be read as the
model winning. The intervals overlap almost entirely, so the ordering is not
established. More importantly the comparison is **biased in the model's
favour**: all 58 of these guides appear in its CHANGE-seq training data,
under a different assay. MIT and CFD had no opportunity to learn anything
about them. A fair comparison needs guides the model has never seen.

### Scope

These sites are the reachable CRISPR-Bulge candidates for each guide, not the
output of a genome-wide scan, so the guide-level aggregates approximate rather
than reproduce what the interface computes after a batch scan. 58 guides, one
assay, one cell type. The correlations are associations, not a validation of
guide selection in general.

### The same comparison without the shared guides

Everything above comes from the split in which all 58 test guides also appear
in training under the other assay. `ml/prepare_data.py --exclude-test-guides`
withholds them: 58 of 110 CHANGE-seq guides are dropped, leaving 42 training
and 10 validation guides, 17,611 training rows against 26,725. The test set is
unchanged, so the baselines are identical and only the model differs.

| Scorer | AUPRC | 95% CI | AUROC | 95% CI |
| --- | ---: | --- | ---: | --- |
| MIT | 0.3735 | [0.3375, 0.4390] | 0.8081 | [0.7855, 0.8575] |
| CFD | 0.4331 | [0.3717, 0.4965] | 0.8709 | [0.8499, 0.8888] |
| CNN-BiLSTM, shared guides in training | 0.4310 | [0.3207, 0.5784] | 0.9013 | [0.8728, 0.9273] |
| **CNN-BiLSTM, shared guides withheld** | **0.3733** | [0.2746, 0.5197] | **0.8862** | [0.8561, 0.9137] |

The model's AUPRC falls from 0.4310 to 0.3733 -- from level with CFD to level
with MIT (0.3735). Its AUROC falls from 0.9013 to 0.8862.

| Comparison | Metric | Shared guides in training | Shared guides withheld |
| --- | --- | --- | --- |
| model - CFD | AUROC | +0.0310, p = 0.066 | +0.0152, p = 0.357 |
| model - CFD | AUPRC | +0.0138, p = 0.954 | -0.0449, p = 0.668 |
| **model - MIT** | AUROC | +0.0899, p < 0.001 | **+0.0741, p < 0.001** |

What survives the strict split: **the model beats MIT on AUROC**, with an
interval that excludes zero either way round. What does not: any reading in
which the model matched CFD. The AUROC difference between them was the one
comparison that came close before (p = 0.066); it is now nowhere near
(p = 0.357).

### The direction that reverses

The clearest evidence that the overlap was doing the work is in the
correlation with what GUIDE-seq actually measured per guide:

| Risk measure | Shared guides in training | Shared guides withheld |
| --- | ---: | ---: |
| MIT specificity | +0.622 | +0.622 |
| Worst CFD | +0.564 | +0.564 |
| Worst model | **+0.666** | **+0.518** |

MIT and CFD do not move, because nothing about them changed. The model goes
from the best of the three at tracking measured burden to the worst. The
intervals overlap in both columns, so neither ordering is established on its
own -- but a reversal of that size, from a change that affects only the model,
is what contamination looks like.

Guide-level agreement moves the same way: MIT against the model falls from
rho 0.536 to 0.441, while MIT against CFD stays at 0.652.

Attention survives, weaker. The peak stays at position 19, the 3'/5' ratio
falls from 1.45x to 1.20x, and the correlation with MIT position penalties
from r = 0.892 (p = 1.2e-07) to r = 0.471 (p = 0.036). Still positive, still
significant, on half the training guides.

### Which number to quote

The strict split is the fair comparison against MIT and CFD, because neither
baseline had any opportunity to learn from these guides. The original split
measures something real too -- whether a model trained on in-vitro data
transfers to the same guides measured in cells -- but it cannot be used to
rank the model against a published scorer. Both are reported here for that
reason; `ml/models_strict/` holds the strict checkpoint and its intervals.

## 6. Summary of what can be claimed

1. CFD is implemented correctly and verified against the reference on 50,000
   random triples.
2. A sequence-only neural network **beats MIT on AUROC**, by +0.0741 with an
   interval excluding zero, and does so on guides it has never seen. Trained
   on 17.6k rows in under a minute.
3. It does **not** beat CFD. On the split where the test guides were also in
   training it looked level with CFD on AUPRC; withholding them drops it to
   MIT's level (0.3733 against 0.3735), and no comparison between the model
   and CFD is significant on either metric.
4. Its attention recovers the seed region unsupervised, correlating with
   experimentally measured weights at r = 0.892 with a clean permutation
   control, and at r = 0.471 (p = 0.036) when trained without the shared
   guides.
5. Ranking guides by any of the three measures correlates with the off-target
   burden GUIDE-seq actually measured (rho 0.52 to 0.62 on the strict split,
   all significant). The three agree with each other moderately but pick
   different guides at the risky extreme.
6. Chromatin accessibility is associated with cellular off-target activity
   (p = 3.1e-09) with an in-vitro null control, and the association is
   confined to weak-binding sites as the literature predicts.
7. That association does **not** translate into better ranking under the
   combination methods tested.

## 7. Limitations

- The engine reaches only 7.9% of CHANGE-seq positives and 56.0% of GUIDE-seq
  positives. Bulge and non-NGG PAM support would raise this ceiling; neither
  is implemented.
- The headline split has all 58 test guides in training under the other
  assay. Section 5 quantifies what that was worth: AUPRC 0.4310 against
  0.3733, and the correlation with measured burden 0.666 against 0.518.
  Quote the strict numbers when comparing against MIT or CFD.
- No comparison between CFD and the model is statistically established, on
  either split. Only the model's and CFD's advantage over MIT on AUROC is.
- The strict split trains on 42 guides. Some of the drop is the fair
  comparison and some is simply less data; the two cannot be separated
  without more guides.
- Model probabilities are uncalibrated for the test prevalence.
- The accessibility tracks match the cell lineage but not the donors or the
  exact activation protocol of the CRISPR experiments.
- Accessibility was read at a single window size (+/- 250 bp); no sensitivity
  analysis was run.

## 8. Reproducing

```bash
# dependencies (Python 3.11)
python3.11 -m venv .venv-ml
.venv-ml/bin/python -m pip install -r requirements-ml.txt

# data (~635 MB, Git LFS)
GIT_LFS_SKIP_SMUDGE=1 git clone --depth 1 \
  https://github.com/OrensteinLab/CRISPR-Bulge.git ~/crispr_data
cd ~/crispr_data && git lfs pull --include="files/datasets.zip"
unzip -q files/datasets.zip -d files/

# pipeline
python3 ml/inspect_data.py ~/crispr_data        # dataset composition
python3 ml/reachability.py ~/crispr_data        # engine coverage ceiling
python3 ml/prepare_data.py ~/crispr_data        # -> ml/data/*.npz
.venv-ml/bin/python ml/train_model.py            # -> ml/models/
.venv-ml/bin/python ml/train_model.py --shuffle-labels   # attention control
.venv-ml/bin/python ml/encode_setup.py --search
.venv-ml/bin/python ml/encode_setup.py --download ENCFF093FUQ
.venv-ml/bin/python ml/add_accessibility.py ml/encode/ENCFF093FUQ.bigWig
.venv-ml/bin/python ml/compare_scorers.py          # intervals and agreement
.venv-ml/bin/python ml/export_onnx.py              # -> worker/offtarget.onnx

# strict evaluation: the test set's guides withheld from training
python3 ml/prepare_data.py ~/crispr_data --exclude-test-guides
.venv-ml/bin/python ml/train_model.py \
    --data-dir ml/data_strict --model-dir ml/models_strict
.venv-ml/bin/python ml/compare_scorers.py \
    --data-dir ml/data_strict --model-dir ml/models_strict
```

`ml/data/` and `ml/encode/` are not in Git: the npz files are regenerable and
the bigWig tracks are ~1 GB each.

## 9. Next steps

- More guides, on both sides. Every interval is wide because the test set has
  58 guides, and the strict split now trains on 42; no amount of care in the
  analysis fixes either.
- A model that earns its place. On the strict split the network matches MIT
  and loses to CFD, so the case for it is currently the AUROC margin over MIT
  and the inspectable attention, not better ranking. Feeding CFD in as an
  input feature, rather than treating it only as a baseline, is the obvious
  next attempt.
- Optionally, feeding CFD to the network as an input feature rather than
  treating it only as a baseline.
