"""Read the two Dataset S3 layouts and distinguish records from sequencing reads."""
from pathlib import Path

import numpy as np
import pandas as pd


SITES = ("crRNA-site1", "crRNA-site2")
LENGTHS = (2, 3, 4)
KEY = ["Target site", "Microhomology length (bp)"]
READS = ["Mutant reads with motif", "Total mutant reads"]
RECORDS = ["Records with motif", "Total mutant records"]
PERCENT = "Percent of mutant reads"


def figure3_rows(path: Path) -> pd.DataFrame:
    # The preprint includes two Figure 2 tables above the Figure 3 header.
    with pd.ExcelFile(path) as book:
        raw = book.parse("Fig.3B-G_raw", header=None, usecols=[0, 1])
        header = raw.index[(raw[0] == "crRNA") & (raw[1] == "Injection strategy")]
        if len(header) != 1:
            raise ValueError("Expected one Figure 3 header in Fig.3B-G_raw.")
        return book.parse("Fig.3B-G_raw", header=int(header[0]))


def _counts(frame: pd.DataFrame, columns: list[str], sheet: str) -> np.ndarray:
    values = frame[columns].to_numpy(dtype=float)
    totals = values[:, :1]
    if (not np.isfinite(values).all() or (values < 0).any()
            or (values != np.floor(values)).any() or (totals <= 0).any()
            or (values[:, 1:].sum(axis=1) > totals[:, 0]).any()):
        raise ValueError(f"Invalid or missing counts in {sheet}. Use the saved workbook.")
    return values


def _pooled_table(book: pd.ExcelFile) -> pd.DataFrame:
    names = [s for s in ("Fig.3L_pooled", "Fig.3I") if s in book.sheet_names]
    if not names:
        raise ValueError("Expected a Fig.3L_pooled or Fig.3I summary sheet.")
    pooled = book.parse(names[0], header=3)
    if len(names) == 2 and not pooled.equals(book.parse(names[1], header=3)):
        raise ValueError("Conflicting summaries in Fig.3L_pooled and Fig.3I.")
    pooled.attrs["source_sheet"] = names[0]
    return pooled


def _check_summary(pooled: pd.DataFrame, columns: list[str]) -> np.ndarray:
    sheet = pooled.attrs["source_sheet"]
    hits, total = columns
    values = _counts(pooled, [total, hits], sheet)
    for _, group in pooled.groupby("Target site"):
        if group[total].nunique() != 1 or group[hits].sum() > group[total].iloc[0]:
            raise ValueError(f"Inconsistent {total.lower()} in {sheet}.")
    return 100 * values[:, 1] / values[:, 0]


def panel_l(path: Path) -> tuple[pd.DataFrame, pd.DataFrame | None]:
    """Return a checked pooled table and, when present, its sample-level data."""
    with pd.ExcelFile(path) as book:
        pooled = _pooled_table(book)
        sheet = pooled.attrs["source_sheet"]
        keys = set(zip(pooled[KEY[0]], pooled[KEY[1]]))
        if len(pooled) != 6 or keys != {(s, k) for s in SITES for k in LENGTHS}:
            raise ValueError(f"Expected one {sheet} row for each site and motif length.")
        expected = _check_summary(pooled, READS)
        if not np.allclose(pooled[PERCENT], expected, atol=1e-8, rtol=0):
            raise ValueError(f"{sheet} percentages disagree with the recorded counts.")

        if "Fig.3L" not in book.sheet_names:
            if any(name in pooled for name in RECORDS):
                raise ValueError(f"The revised {sheet} summary requires the Fig.3L sample sheet.")
            # The preprint used read-based headings for counts of distinct records.
            return pooled.rename(columns=dict(zip(READS + [PERCENT], RECORDS + ["Percent of records"]))), None

        _check_summary(pooled, RECORDS)
        data = book.parse("Fig.3L")
        reference = book.parse("Fig.3H-J")
        site_ids = reference["Target_site"].str.replace("_", "-", regex=False).tolist()
        if (data["Target site"].tolist() != np.repeat(SITES, 15).tolist()
                or data["Target site"].tolist() != site_ids
                or data["Sample"].isna().any() or not data["Sample"].is_unique
                or data["Sample"].tolist() != reference["sample"].tolist()):
            raise ValueError("Check Fig.3L sample order and site labels against Fig.3H-J.")
        repair = book.parse("Fig.3K")

    reads = [f"{k}-bp reads" for k in LENGTHS]
    percentages = [f"{k}-bp (%)" for k in LENGTHS]
    counts = _counts(data, ["Total mutant reads", *reads], "Fig.3L")
    if not np.allclose(data[percentages], 100 * counts[:, 1:] / counts[:, :1], atol=1e-8, rtol=0):
        raise ValueError("Fig.3L percentages disagree with sample read counts.")

    for site in SITES:
        group = data[data["Target site"] == site]
        pooled_site = pooled[pooled["Target site"] == site].sort_values(KEY[1])
        total = group["Total mutant reads"].sum()
        if ((pooled_site[READS[1]] != total).any()
                or not np.array_equal(pooled_site[READS[0]].to_numpy(), group[reads].sum().to_numpy())):
            raise ValueError(f"{sheet} pooled read counts disagree with Fig.3L for {site}.")
        mmej = repair.loc[
            (repair["Site"] == site.removeprefix("crRNA-")) & (repair["repair_type"] == "MMEJ"),
            "percent_of_mutant_reads",
        ]
        if len(mmej) != 1 or not np.isclose(mmej.iloc[0], pooled_site[PERCENT].sum(), atol=1e-8, rtol=0):
            raise ValueError(f"Fig.3K and Fig.3L disagree on the pooled percentage for {site}.")
    return pooled, data
