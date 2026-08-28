from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]

SINGLE = ROOT / (
    "results/single_gene_missingness_sensitivity.csv"
)

RANDOM = ROOT / (
    "results/random_missingness_burden_summary.csv"
)

TARGETED = ROOT / (
    "results/targeted_missingness_sensitivity.csv"
)

SUMMARY = ROOT / (
    "results/missing_data_robustness_summary.csv"
)


def test_single_gene_missingness_has_all_genes():
    df = pd.read_csv(SINGLE)

    assert len(df) == 11

    expected = {
        "MKI67",
        "MDM2",
        "NFE2L2",
        "NAMPT",
        "BCL2",
        "TP53",
        "GPX4",
        "BAX",
        "ACSL4",
        "ABCB1",
        "MYC",
    }

    assert set(df["MissingGene"]) == expected


def test_bcl2_is_most_sensitive_single_missing_gene():
    df = pd.read_csv(SINGLE)

    top = df.sort_values(
        "AUCDrop",
        ascending=False
    ).iloc[0]

    assert top["MissingGene"] == "BCL2"

    assert np.isclose(
        top["ROC_AUC"],
        0.849,
        atol=0.002
    )

    assert top["AUCDrop"] > 0.05

    assert top["ClassFlipRate"] > 0.10


def test_random_missingness_progressively_degrades():
    df = pd.read_csv(RANDOM).sort_values(
        "MissingGenesPerPatient"
    )

    assert list(
        df["MissingGenesPerPatient"]
    ) == [
        0,
        1,
        2,
        3,
        4,
        5,
    ]

    assert np.all(
        np.diff(
            df["AUC_Median"].to_numpy()
        ) < 0
    )

    assert np.all(
        np.diff(
            df["Brier_Median"].to_numpy()
        ) > 0
    )

    assert np.all(
        np.diff(
            df["ClassFlipRate_Median"].to_numpy()
        ) > 0
    )


def test_random_five_gene_missingness():
    df = pd.read_csv(RANDOM)

    row = df[
        df["MissingGenesPerPatient"] == 5
    ].iloc[0]

    assert np.isclose(
        row["AUC_Median"],
        0.834,
        atol=0.002
    )

    assert row["ClassFlipRate_Median"] > 0.11


def test_targeted_missingness_is_more_damaging():
    random_df = pd.read_csv(RANDOM)

    targeted_df = pd.read_csv(TARGETED)

    random5 = random_df[
        random_df["MissingGenesPerPatient"] == 5
    ].iloc[0]

    targeted5 = targeted_df[
        targeted_df["MissingGeneCount"] == 5
    ].iloc[0]

    assert targeted5["ROC_AUC"] < random5["AUC_Median"]

    assert (
        targeted5["ClassFlipRate"]
        > random5["ClassFlipRate_Median"]
    )

    assert np.isclose(
        targeted5["ROC_AUC"],
        0.610,
        atol=0.002
    )


def test_missingness_summary_domains():
    df = pd.read_csv(SUMMARY)

    assert len(df) == 3

    expected = {
        "Single-gene missingness",
        "Random missingness burden",
        "Targeted missingness",
    }

    assert set(df["Domain"]) == expected
