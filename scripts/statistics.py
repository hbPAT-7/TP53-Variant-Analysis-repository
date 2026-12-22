"""All frequencies are shares of retained ClinVar records or annotated records."""

import pandas as pd

DIMENSIONS = [
    "VariantType",
    "ClinicalSignificance",
    "ReviewStatus",
    "AnnotationStatus",
    "Consequence",
]


def counts(data, column):
    series = data[column].dropna()
    if column == "Consequence":
        series = series[series != ""]
    return series.value_counts().sort_index().sort_values(ascending=False, kind="stable")


def summarize(data):
    rows = []
    for field in DIMENSIONS:
        values = counts(data, field)
        total = int(values.sum())
        for label, number in values.items():
            rows.append([field, label, number, total, round(100 * number / total, 4)])
    return pd.DataFrame(
        rows, columns=["Dimension", "Category", "Records", "Denominator", "Percent"]
    )


def positions(data):
    return data.groupby("Position").size().rename("Records").reset_index()
