from pathlib import Path

import joblib
import numpy as np
import pandas as pd

from sklearn.metrics import (
    roc_auc_score,
    brier_score_loss,
)

MODEL_FILE = Path(
    "../C10_PredictiveModeling/results/"
    "cross_platform_logistic_model.joblib"
)

CAL_FILE = Path(
    "../C10_PredictiveModeling/results/"
    "training_only_probability_calibrator.joblib"
)

REFERENCE_FILE = Path(
    "../C15_SingleSampleTransportability/results/"
    "frozen_platform_reference_200.joblib"
)

HOLDOUT_FILE = Path(
    "../C15_SingleSampleTransportability/results/"
    "frozen_platform_reference_200_holdout_predictions.csv"
)

META_FILE = Path(
    "../C09_ExternalValidation/data/processed/"
    "metabric_13gene_clinical.csv"
)

DETAIL_OUT = Path(
    "results/random_missingness_burden_repeats.csv"
)

SUMMARY_OUT = Path(
    "results/random_missingness_burden_summary.csv"
)

model_bundle = joblib.load(MODEL_FILE)
cal_bundle = joblib.load(CAL_FILE)
ref_bundle = joblib.load(REFERENCE_FILE)

model = model_bundle["model"]
calibrator = cal_bundle["calibrator"]
features = model_bundle["features"]

ref_mean = ref_bundle["reference_mean"]
ref_sd = ref_bundle["reference_sd"]

raw_threshold = float(
    model_bundle["threshold"]
)

holdout_pred = pd.read_csv(HOLDOUT_FILE)
meta = pd.read_csv(META_FILE)

holdout = (
    holdout_pred[["SampleID"]]
    .merge(
        meta[["SampleID"] + features],
        on="SampleID",
        how="left",
        validate="one_to_one"
    )
)

y = holdout_pred["TNBC"].astype(int).to_numpy()

X = holdout[features].astype(float)

Z0 = (
    X - ref_mean
) / ref_sd

Z0_array = Z0.to_numpy()

baseline_logit = model.decision_function(Z0)

baseline_raw = model.predict_proba(
    Z0
)[:, 1]

baseline_cal = calibrator.predict_proba(
    baseline_logit.reshape(-1, 1)
)[:, 1]

baseline_class = (
    baseline_raw >= raw_threshold
).astype(int)

baseline_auc = roc_auc_score(
    y,
    baseline_cal
)

baseline_brier = brier_score_loss(
    y,
    baseline_cal
)

missing_counts = [
    0,
    1,
    2,
    3,
    4,
    5,
]

REPEATS = 100

rng = np.random.default_rng(42)

rows = []

for k in missing_counts:

    for repeat in range(REPEATS):

        Z = Z0_array.copy()

        if k > 0:

            for i in range(len(Z)):

                missing_idx = rng.choice(
                    len(features),
                    size=k,
                    replace=False
                )

                # frozen-reference mean imputation
                # => standardized value z = 0
                Z[i, missing_idx] = 0.0

        logit = model.decision_function(Z)

        raw = model.predict_proba(
            Z
        )[:, 1]

        cal = calibrator.predict_proba(
            logit.reshape(-1, 1)
        )[:, 1]

        pred_class = (
            raw >= raw_threshold
        ).astype(int)

        auc = roc_auc_score(
            y,
            cal
        )

        brier = brier_score_loss(
            y,
            cal
        )

        rows.append({
            "MissingGenesPerPatient": k,
            "Repeat": repeat + 1,
            "ROC_AUC": auc,
            "AUCDrop":
                baseline_auc - auc,
            "Brier": brier,
            "BrierIncrease":
                brier - baseline_brier,
            "MeanCalibratedProbability":
                cal.mean(),
            "ProbabilityCorrelationWithBaseline":
                np.corrcoef(
                    baseline_cal,
                    cal
                )[0, 1],
            "MedianAbsoluteProbabilityDifference":
                np.median(
                    np.abs(
                        cal - baseline_cal
                    )
                ),
            "ClassFlipRate":
                np.mean(
                    pred_class != baseline_class
                ),
        })

result = pd.DataFrame(rows)

DETAIL_OUT.parent.mkdir(
    parents=True,
    exist_ok=True
)

result.to_csv(
    DETAIL_OUT,
    index=False
)

summary = (
    result.groupby(
        "MissingGenesPerPatient"
    )
    .agg(
        AUC_Median=(
            "ROC_AUC",
            "median"
        ),
        AUC_P025=(
            "ROC_AUC",
            lambda x: np.percentile(x, 2.5)
        ),
        AUC_P975=(
            "ROC_AUC",
            lambda x: np.percentile(x, 97.5)
        ),
        AUCDrop_Median=(
            "AUCDrop",
            "median"
        ),
        Brier_Median=(
            "Brier",
            "median"
        ),
        BrierIncrease_Median=(
            "BrierIncrease",
            "median"
        ),
        MeanProbability_Median=(
            "MeanCalibratedProbability",
            "median"
        ),
        Correlation_Median=(
            "ProbabilityCorrelationWithBaseline",
            "median"
        ),
        MedianAbsDiff_Median=(
            "MedianAbsoluteProbabilityDifference",
            "median"
        ),
        ClassFlipRate_Median=(
            "ClassFlipRate",
            "median"
        ),
        ClassFlipRate_P025=(
            "ClassFlipRate",
            lambda x: np.percentile(x, 2.5)
        ),
        ClassFlipRate_P975=(
            "ClassFlipRate",
            lambda x: np.percentile(x, 97.5)
        ),
    )
    .reset_index()
)

summary.to_csv(
    SUMMARY_OUT,
    index=False
)

print(
    "===== C17 Random Missingness Burden ====="
)

print("\nBaseline:")
print(
    "ROC-AUC:",
    f"{baseline_auc:.3f}"
)
print(
    "Brier:",
    f"{baseline_brier:.3f}"
)

print(
    "\n===== Missingness Results ====="
)

print(
    summary.to_string(
        index=False,
        float_format=lambda x: f"{x:.3f}"
    )
)

print(
    "\nImputation:"
)
print(
    "Frozen platform-reference mean "
    "(standardized value z=0)."
)

print(
    "Missing genes are independently randomized "
    "for each patient and repeat."
)

print(
    "Repeats per missingness level:",
    REPEATS
)

print("\nOutputs:")
print(DETAIL_OUT)
print(SUMMARY_OUT)
