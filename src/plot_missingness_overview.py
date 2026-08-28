from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt


RANDOM = Path(
    "results/random_missingness_burden_summary.csv"
)

TARGETED = Path(
    "results/targeted_missingness_sensitivity.csv"
)

OUTPUT = Path(
    "figures/missingness_robustness_overview.png"
)

random_df = pd.read_csv(RANDOM)
targeted_df = pd.read_csv(TARGETED)

fig, axes = plt.subplots(
    1,
    3,
    figsize=(14, 4.8)
)

# --------------------------------------------------
# ROC-AUC
# --------------------------------------------------

axes[0].plot(
    random_df["MissingGenesPerPatient"],
    random_df["AUC_Median"],
    marker="o",
    label="Random missingness"
)

axes[0].plot(
    targeted_df["MissingGeneCount"],
    targeted_df["ROC_AUC"],
    marker="s",
    label="Targeted missingness"
)

axes[0].set_xlabel(
    "Number of Missing Genes"
)

axes[0].set_ylabel(
    "ROC-AUC"
)

axes[0].set_title(
    "Discrimination"
)

axes[0].legend(
    fontsize=8
)

axes[0].grid(
    alpha=0.2
)

# --------------------------------------------------
# Brier
# --------------------------------------------------

axes[1].plot(
    random_df["MissingGenesPerPatient"],
    random_df["Brier_Median"],
    marker="o",
    label="Random missingness"
)

axes[1].plot(
    targeted_df["MissingGeneCount"],
    targeted_df["Brier"],
    marker="s",
    label="Targeted missingness"
)

axes[1].set_xlabel(
    "Number of Missing Genes"
)

axes[1].set_ylabel(
    "Brier Score"
)

axes[1].set_title(
    "Probability Quality"
)

axes[1].legend(
    fontsize=8
)

axes[1].grid(
    alpha=0.2
)

# --------------------------------------------------
# Class flip
# --------------------------------------------------

axes[2].plot(
    random_df["MissingGenesPerPatient"],
    random_df["ClassFlipRate_Median"],
    marker="o",
    label="Random missingness"
)

axes[2].plot(
    targeted_df["MissingGeneCount"],
    targeted_df["ClassFlipRate"],
    marker="s",
    label="Targeted missingness"
)

axes[2].set_xlabel(
    "Number of Missing Genes"
)

axes[2].set_ylabel(
    "Class Flip Rate"
)

axes[2].set_title(
    "Frozen-Threshold Instability"
)

axes[2].legend(
    fontsize=8
)

axes[2].grid(
    alpha=0.2
)

fig.suptitle(
    "C17 Missing-Data Robustness of the Frozen 11-Gene TNBC Model",
    fontsize=14
)

fig.text(
    0.5,
    0.01,
    "Reference-mean imputation was used for all missing genes. "
    "Targeted removal follows observed single-gene sensitivity and is a retrospective stress test.",
    ha="center",
    fontsize=9
)

fig.tight_layout(
    rect=[0, 0.05, 1, 0.93]
)

OUTPUT.parent.mkdir(
    parents=True,
    exist_ok=True
)

fig.savefig(
    OUTPUT,
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print(
    "===== C17 Missingness Overview Figure ====="
)

print(
    "Random missingness levels:",
    len(random_df)
)

print(
    "Targeted missingness levels:",
    len(targeted_df)
)

print(
    "Random 5-gene AUC:",
    f"{random_df.loc[random_df['MissingGenesPerPatient'] == 5, 'AUC_Median'].iloc[0]:.3f}"
)

print(
    "Targeted 5-gene AUC:",
    f"{targeted_df.loc[targeted_df['MissingGeneCount'] == 5, 'ROC_AUC'].iloc[0]:.3f}"
)

print(
    "\nOutput:",
    OUTPUT
)
