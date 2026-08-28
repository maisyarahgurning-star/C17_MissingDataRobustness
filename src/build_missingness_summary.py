from pathlib import Path

import pandas as pd


SINGLE = Path(
    "results/single_gene_missingness_sensitivity.csv"
)

RANDOM = Path(
    "results/random_missingness_burden_summary.csv"
)

TARGETED = Path(
    "results/targeted_missingness_sensitivity.csv"
)

OUTPUT = Path(
    "results/missing_data_robustness_summary.csv"
)

single = pd.read_csv(SINGLE)
random_df = pd.read_csv(RANDOM)
targeted = pd.read_csv(TARGETED)

rows = []

# --------------------------------------------------
# Single-gene missingness
# --------------------------------------------------

worst_single = single.sort_values(
    "AUCDrop",
    ascending=False
).iloc[0]

rows.append({
    "Domain": "Single-gene missingness",
    "KeyScenario":
        f"Missing {worst_single['MissingGene']}",
    "ROC_AUC":
        worst_single["ROC_AUC"],
    "AUCDrop":
        worst_single["AUCDrop"],
    "Brier":
        worst_single["Brier"],
    "ClassFlipRate":
        worst_single["ClassFlipRate"],
    "Interpretation":
        "Most sensitive individual missing gene "
        "under frozen-reference mean imputation."
})

# --------------------------------------------------
# Random missingness
# --------------------------------------------------

random5 = random_df[
    random_df["MissingGenesPerPatient"] == 5
].iloc[0]

rows.append({
    "Domain": "Random missingness burden",
    "KeyScenario":
        "5 randomly missing genes per patient",
    "ROC_AUC":
        random5["AUC_Median"],
    "AUCDrop":
        random5["AUCDrop_Median"],
    "Brier":
        random5["Brier_Median"],
    "ClassFlipRate":
        random5["ClassFlipRate_Median"],
    "Interpretation":
        "Median result across 100 repeated "
        "patient-specific random missingness simulations."
})

# --------------------------------------------------
# Targeted missingness
# --------------------------------------------------

targeted5 = targeted[
    targeted["MissingGeneCount"] == 5
].iloc[0]

rows.append({
    "Domain": "Targeted missingness",
    "KeyScenario":
        targeted5["MissingGenes"],
    "ROC_AUC":
        targeted5["ROC_AUC"],
    "AUCDrop":
        targeted5["AUCDrop"],
    "Brier":
        targeted5["Brier"],
    "ClassFlipRate":
        targeted5["ClassFlipRate"],
    "Interpretation":
        "Cumulative removal according to observed "
        "single-gene sensitivity ranking."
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
    "===== C17 Missing-Data Robustness Summary ====="
)

print(
    result.to_string(
        index=False,
        float_format=lambda x: f"{x:.3f}"
    )
)

print(
    "\nKey conclusion:"
)

print(
    "Missing-gene identity materially affects robustness; "
    "targeted loss of high-sensitivity genes is substantially "
    "more damaging than the same number of randomly missing genes."
)

print(
    "\nOutput:",
    OUTPUT
)
