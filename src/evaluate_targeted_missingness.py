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

SENSITIVITY_FILE = Path(
    "results/single_gene_missingness_sensitivity.csv"
)

OUTPUT = Path(
    "results/targeted_missingness_sensitivity.csv"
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

sensitivity = pd.read_csv(
    SENSITIVITY_FILE
).sort_values(
    "AUCDrop",
    ascending=False
)

ranked_genes = sensitivity[
    "MissingGene"
].tolist()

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

rows = []

for k in range(0, 6):

    missing_genes = ranked_genes[:k]

    Z = Z0.copy()

    for gene in missing_genes:
        Z[gene] = 0.0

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
        "MissingGeneCount": k,
        "MissingGenes":
            "None"
            if k == 0
            else ",".join(missing_genes),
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

OUTPUT.parent.mkdir(
    parents=True,
    exist_ok=True
)

result.to_csv(
    OUTPUT,
    index=False
)

print(
    "===== C17 Targeted Missingness Sensitivity ====="
)

print(
    "\nSingle-gene sensitivity ranking:"
)

print(
    " > ".join(ranked_genes)
)

print(
    "\n===== Targeted Missingness Results ====="
)

print(
    result.to_string(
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
    "Targeting rule:"
)
print(
    "Genes are removed cumulatively according "
    "to observed single-gene AUC-drop ranking."
)

print(
    "\nImportant: this is a retrospective stress test, "
    "not a feature-selection procedure."
)

print("\nOutput:", OUTPUT)
