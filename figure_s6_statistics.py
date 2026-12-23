"""Reproduce the four-lineage comparisons for Figure S6A from either Dataset S7 archive."""

from __future__ import annotations

import argparse
import csv
import hashlib
from collections import defaultdict
from math import isclose
from pathlib import Path
from statistics import mean, stdev

from openpyxl import load_workbook
from scipy.stats import t as t_dist, ttest_ind
from statsmodels.stats.multitest import multipletests

from scripts.source_files import S6_WORKBOOK as WORKBOOK, workbook_path

OUTPUTS = {"revised": "Figure_S6_statistics.csv", "bioRxiv": "Figure_S6_statistics_bioRxiv.csv"}
# Three archived four-lineage files differ in workbook formatting.
ARCHIVES = {
    "451694d2e728914a184cfbc38bd50debb4b96ad4c55ba46c90aafac24f589c1b": "revised",
    "4aab490d4e5abf8d615b2add4a93d09a420cea1775f08e7251021c418d49eda1": "revised",
    "bbd1cde545131fa8533beaeae758c55aed748a41dfdd45e78294819146141b86": "revised",
    "634f4916a422c57c09783fb3eceb10a9ec13553a56fb38140771c132b142b282": "revised",
    "a429d97925f768725c21ad009c0169b04aa422afa0cbe9b4b6997d55178cb3df": "bioRxiv",
}
EDITS = ("AC50C6", "AC54D5")
CONTROLS = ("WT-1", "WT-2")
LINEAGES = CONTROLS + EDITS
DAYS = (3, 9, 15)


def identify(source: Path) -> tuple[Path, str]:
    """Distinguish releases that share a filename and verify the input before analysis."""
    path = workbook_path(source, WORKBOOK) if source.is_dir() else source
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest not in ARCHIVES:
        raise ValueError(
            "Unknown Dataset S7 file. Use the original four- or six-lineage workbook. "
            "Saving it again in Excel changes the SHA-256 checksum."
        )
    return path, ARCHIVES[digest]


def table(sheet, column):
    for i, row in enumerate(sheet.iter_rows(min_row=7, values_only=True), 7):
        if not any(v is not None for v in row):
            break
        if row[column] in LINEAGES:
            yield i, row


def observations(src: Path):
    """Check the 12 shared summaries and retain cell addresses for the selected archive."""
    groups, addresses = defaultdict(list), defaultdict(list)
    required = {(d, k) for d in DAYS for k in LINEAGES}
    wb = load_workbook(src, data_only=True, read_only=True)
    try:
        for i, row in table(wb["Cellular PST"], 4):
            if row[6] != "Yes":
                continue
            key = row[2], row[4]
            groups[key].append(row[7])
            addresses[key].append("H" + str(i))
        if set(groups) != required or sum(map(len, groups.values())) != 34:
            raise ValueError("Unexpected observations in Cellular PST.")
        pending = required.copy()
        for i, row in table(wb["Fig.S6A-C"], 1):
            group, day, n, avg, sd = row[1:6]
            key = day, group
            if key not in pending:
                raise ValueError(f"Duplicate or unknown summary in row {i}.")
            pending.remove(key)
            x = groups[key]
            if (n != len(x) or not isclose(mean(x), avg, abs_tol=1e-10)
                    or not isclose(stdev(x), sd, abs_tol=1e-10)):
                raise ValueError(f"Inconsistent summary in row {i}.")
        if pending:
            raise ValueError("Missing lineage/day summary.")
    finally:
        wb.close()
    if any(groups[3, name] != [0, 0, 0] for name in EDITS):
        raise ValueError("Expected the day-3 below-limit entries.")
    return groups, addresses


def stars(p: float | None) -> str:
    if p is None:
        return "NT"
    if not 0 <= p <= 1:
        raise ValueError("Invalid probability.")
    for threshold, mark in ((0.0001, "****"), (0.001, "***"), (0.01, "**"), (0.05, "*")):
        if p <= threshold:
            return mark
    return "ns"


def fixed_contrast(groups, day):
    """Estimate separate culture variances conditional on the four observed lineages."""
    samples = [groups[day, name] for name in EDITS + CONTROLS]
    weights = (0.5, 0.5, -0.5, -0.5)
    if any(len(a) < 2 for a in samples):
        raise ValueError("Each lineage must have at least two observations.")
    delta = sum(c * mean(a) for c, a in zip(weights, samples))
    parts = [c**2 * stdev(a)**2 / len(a) for c, a in zip(weights, samples)]
    variance = sum(parts)
    se = variance**0.5
    df = variance**2 / sum(b**2 / (len(a) - 1) for b, a in zip(parts, samples))
    t = delta / se
    return delta, se, t, df, float(2 * t_dist.sf(abs(t), df))


def compare(groups, cells):
    """Apply Holm correction separately to the two families of day-9 and day-15 tests."""
    rows = []
    for day in DAYS:
        q = {name: mean(groups[day, name]) for name in LINEAGES}
        wt = [q[k] for k in CONTROLS]
        # Day-3 zeros encode measurements below the limit of quantification.
        edited = [q[k] for k in EDITS] if day != 3 else []
        row = dict(
            panel="S6A", day=day, comparison="Edited vs wild type",
            unit="culture within fixed lineage",
            scope="post hoc contrast restricted to the four named lineages",
            n_wt_lineages=2, n_edited_lineages=2,
            wt_mean_fmol_cell=mean(wt), edited_mean_fmol_cell=mean(edited) if edited else "<LOQ",
            wt_sd_between_lineages=stdev(wt),
            edited_sd_between_lineages=stdev(edited) if edited else "",
            diff_edited_minus_wt=mean(edited) - mean(wt) if edited else "",
            pct_lower_than_wt=100 * (1 - mean(edited) / mean(wt)) if edited else "",
            contrast_se=None,
            test="two-sided Welch-Satterthwaite contrast" if edited else "not tested (edited values below LOQ)",
            t_statistic=None, df=None, p_raw=None, correction="Holm" if edited else "",
            family_size=2 if edited else "", p_holm=None, marker="NT", source_sheet="Cellular PST",
        )
        for k in LINEAGES:
            row[k + "_n_cultures"] = len(groups[day, k])
            row[k + "_contrast_weight"] = (0.5 if k in EDITS else -0.5) if edited else ""
            row[k + "_culture_sd"] = stdev(groups[day, k]) if edited else ""
            row[k + "_mean_fmol_cell"] = "<LOQ" if day == 3 and k in EDITS else q[k]
            row[k + "_cells"] = " ".join(cells[day, k])
        row.update(lineage_Welch_p_raw=None, lineage_Welch_p_holm=None)
        if edited:
            row["lineage_Welch_p_raw"] = float(ttest_ind(edited, wt, equal_var=False).pvalue)
            delta, se, t, df, p = fixed_contrast(groups, day)
            if not isclose(delta, row["diff_edited_minus_wt"], rel_tol=1e-12):
                raise ValueError(f"Inconsistent contrast on day {day}.")
            row.update(contrast_se=se, t_statistic=t, df=df, p_raw=p)
        rows.append(row)
    tested = [r for r in rows if r["p_raw"] is not None]
    for prefix in ("", "lineage_Welch_"):
        adjusted = multipletests([r[prefix + "p_raw"] for r in tested], method="holm")[1]
        for row, p in zip(tested, adjusted):
            row[prefix + "p_holm"] = float(p)
    for row in tested:
        row["marker"] = stars(row["p_holm"])
    return rows


def run_analysis(source: Path, output: Path) -> Path:
    path, version = identify(source)
    rows = compare(*observations(path))
    output.mkdir(parents=True, exist_ok=True)
    result = output / OUTPUTS[version]
    if result.resolve() == path.resolve() or (result.exists() and result.samefile(path)):
        raise ValueError("The result path must differ from the input workbook.")
    with result.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Figure S6A ({version} input): 34 observations from four lineages. Results: {result}")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Dataset S7 workbook or its directory.")
    parser.add_argument("--output", type=Path, default=Path("results"), help="Destination directory.")
    args = parser.parse_args()
    run_analysis(args.source, args.output)
