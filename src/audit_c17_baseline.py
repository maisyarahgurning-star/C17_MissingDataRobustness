from pathlib import Path

import joblib
import pandas as pd

from sklearn.metrics import (
    roc_auc_score,
    brier_score_loss,
)

MODEL = Path(
    "../C10_PredictiveModeling/results/"
    "cross_platform_logistic_model.joblib"
)

CAL = Path(
    "../C10_PredictiveModeling/results/"
    "training_only_probability_calibrator.joblib"
)

REFERENCE = Path(
    "../C15_SingleSampleTransportability/results/"
    "frozen_platform_reference_200.joblib"
)

HOLDOUT = Path(
    "../C15_SingleSampleTransportability/results/"
    "frozen_platform_reference_200_holdout_predictions.csv"
)

META = Path(
    "../C09_ExternalValidation/data/processed/"
    "metabric_13gene_clinical.csv"
)

print(
    "===== C17 Missing-Data Baseline Audit ====="
)

for name, path in [
    ("Frozen C10 model", MODEL),
    ("Frozen Platt calibrator", CAL),
    ("Frozen 200-sample reference", REFERENCE),
    ("C15 holdout predictions", HOLDOUT),
    ("METABRIC expression cohort", META),
]:

    print(f"\n{name}")
    print("Exists:", path.exists())
    print("Path:", path)

model_bundle = joblib.load(MODEL)
ref_bundle = joblib.load(REFERENCE)

features = model_bundle["features"]

print("\n===== Frozen Configuration =====")

print(
    "Features:",
    len(features)
)

print(
    "Feature lists identical:",
    features == ref_bundle["features"]
)

print(
    "Reference platform:",
    ref_bundle["platform"]
)

print(
    "Reference N:",
    ref_bundle["reference_n"]
)

print(
    "Frozen raw threshold:",
    model_bundle["threshold"]
)

pred = pd.read_csv(HOLDOUT)
meta = pd.read_csv(META)

expression = (
    pred[["SampleID"]]
    .merge(
        meta[["SampleID"] + features],
        on="SampleID",
        how="left",
        validate="one_to_one"
    )
)

print("\n===== Holdout Baseline =====")

print(
    "N:",
    len(pred)
)

print(
    "TNBC:",
    int(pred["TNBC"].sum())
)

print(
    "Prevalence:",
    f"{pred['TNBC'].mean():.3f}"
)

p = pred[
    "FrozenReferenceCalibratedProbability"
]

print(
    "Mean calibrated probability:",
    f"{p.mean():.3f}"
)

print(
    "ROC-AUC:",
    f"{roc_auc_score(pred['TNBC'], p):.3f}"
)

print(
    "Brier:",
    f"{brier_score_loss(pred['TNBC'], p):.3f}"
)

print("\n===== Missingness Audit =====")

missing_by_gene = (
    expression[features]
    .isna()
    .sum()
)

print(
    missing_by_gene.to_string()
)

print(
    "\nTotal missing values:",
    int(missing_by_gene.sum())
)

print(
    "Patients with any missing model gene:",
    int(
        expression[features]
        .isna()
        .any(axis=1)
        .sum()
    )
)

print(
    "\nFrozen-reference mean imputation available:",
    "YES"
)

print(
    "Interpretation:",
    "A missing raw-expression value can be replaced "
    "with its frozen platform-reference mean, "
    "which is equivalent to z-score = 0."
)

print(
    "\nC17 baseline ready:",
    "YES"
)
