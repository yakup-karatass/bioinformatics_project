# Scoring and Machine Learning Report

## Status: CFD scoring in production, model and epigenetic analysis complete

The scoring layer now returns CFD alongside MIT for every hit. On top of that,
a training pipeline, a CNN-BiLSTM model with attention, and a chromatin
accessibility analysis have been built and evaluated against published
baselines.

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

The model ties CFD on AUPRC (-0.0021, within noise) and leads on AUROC
(+0.0304). The two metrics disagree because AUROC counts all pairs while AUPRC
weights the top of the ranking, which is the part that matters for guide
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

## 5. Summary of what can be claimed

1. CFD is implemented correctly and verified against the reference.
2. A sequence-only neural network matches CFD on AUPRC and exceeds it on
   AUROC, trained on 27k rows in 38 seconds.
3. Its attention recovers the seed region unsupervised, correlating with
   experimentally measured weights at r = 0.892, with a clean permutation
   control.
4. Chromatin accessibility is associated with cellular off-target activity
   (p = 3.1e-09) with an in-vitro null control, and the association is
   confined to weak-binding sites as the literature predicts.
5. That association does **not** translate into better ranking under the
   combination methods tested.

## 6. Limitations

- The engine reaches only 7.9% of CHANGE-seq positives and 56.0% of GUIDE-seq
  positives. Bulge and non-NGG PAM support would raise this ceiling; neither
  is implemented.
- Test guides all appear in training (different assay, same guides).
- Model probabilities are uncalibrated for the test prevalence.
- The accessibility tracks match the cell lineage but not the donors or the
  exact activation protocol of the CRISPR experiments.
- Accessibility was read at a single window size (+/- 250 bp); no sensitivity
  analysis was run.

## 7. Reproducing

```bash
# dependencies (venv, CPU-only torch)
python3 -m venv ~/mlenv
~/mlenv/bin/pip install torch scikit-learn numpy pyBigWig
sudo apt install -y python3-pandas

# data (~635 MB, Git LFS)
GIT_LFS_SKIP_SMUDGE=1 git clone --depth 1 \
  https://github.com/OrensteinLab/CRISPR-Bulge.git ~/crispr_data
cd ~/crispr_data && git lfs pull --include="files/datasets.zip"
unzip -q files/datasets.zip -d files/

# pipeline
python3 ml/inspect_data.py ~/crispr_data        # dataset composition
python3 ml/reachability.py ~/crispr_data        # engine coverage ceiling
python3 ml/prepare_data.py ~/crispr_data        # -> ml/data/*.npz
~/mlenv/bin/python ml/train_model.py            # -> ml/models/
~/mlenv/bin/python ml/train_model.py --shuffle-labels   # attention control
~/mlenv/bin/python ml/encode_setup.py --search
~/mlenv/bin/python ml/encode_setup.py --download ENCFF093FUQ
~/mlenv/bin/python ml/add_accessibility.py ml/encode/ENCFF093FUQ.bigWig
```

`ml/data/` and `ml/encode/` are not in Git: the npz files are regenerable and
the bigWig tracks are ~1 GB each.

## 8. Next steps

- Web interface (React + IGV.js) showing cut sites and risk profiles on the
  chromosome.
- Bootstrap confidence intervals on the AUPRC differences, which are small
  enough that significance is not established.
- A stricter evaluation excluding the guides shared between train and test.
- Optionally, feeding CFD to the network as an input feature rather than
  treating it only as a baseline.
