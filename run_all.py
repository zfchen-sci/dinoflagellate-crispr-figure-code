from __future__ import annotations

import argparse
import hashlib
import subprocess
import sys
from pathlib import Path

import figure_s6_statistics as s6_stats
from scripts.source_files import S6_WORKBOOK, missing_workbooks, workbook_names, workbook_path
from scripts.validate_outputs import (
    EXPECTED_FIGURE_STEMS,
    REQUIRED_SOURCE_FILES,
    S6_STEM,
    validate_run,
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def clear_generated_outputs(results: Path, figures: Path) -> None:
    for name in ("statistics_results.json", "statistics_results.xlsx", *s6_stats.OUTPUTS.values()):
        (results / name).unlink(missing_ok=True)
    legacy_lowercase_stems = (
        "Supplementary_Figure_S1b",
        "Supplementary_Figure_S1c",
        "Supplementary_Figure_S1d_f",
    )
    for stem in (*EXPECTED_FIGURE_STEMS, S6_STEM, *legacy_lowercase_stems):
        for suffix in ("svg", "pdf", "png"):
            (figures / f"{stem}.{suffix}").unlink(missing_ok=True)


def run(script: Path, source: Path, output: Path) -> None:
    command = [sys.executable, str(script), "--source", str(source), "--output", str(output)]
    subprocess.run(command, check=True)


def resolve_source(root: Path, requested: Path | None, require_s6: bool = False) -> Path:
    required = REQUIRED_SOURCE_FILES + ((S6_WORKBOOK,) if require_s6 else ())
    candidates = [requested.resolve()] if requested else [root, root.parent]
    reports = []
    for folder in candidates:
        missing = missing_workbooks(folder, required)
        if not missing:
            return folder
        reports.append(f"{folder}: missing {', '.join(missing)}")
    detail = "\n".join(reports)
    raise FileNotFoundError(
        f"Required source-data workbooks were not found.\n{detail}\n"
        'Use: python run_all.py --source "path\\to\\source-data"'
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Recalculate statistics and recreate Excel-based figure panels."
    )
    parser.add_argument(
        "--source",
        type=Path,
        default=None,
        help="Folder containing the Source_Data_*.xlsx files, including Dataset S7 if available.",
    )
    parser.add_argument(
        "--require-s6",
        action="store_true",
        help="Require an archived four- or six-lineage Dataset S7 workbook.",
    )
    parser.add_argument("--check-s6-only", action="store_true",
                        help="Validate Dataset S7 alone without changing figures or results.")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    if args.check_s6_only:
        from scripts.plot_figure_s6 import verify_source
        source = args.source or next(
            (p for p in (root, root.parent) if workbook_path(p, S6_WORKBOOK).is_file()), root
        )
        verify_source(source)
        return
    source = resolve_source(root, args.source, args.require_s6)
    include_s6 = workbook_path(source, S6_WORKBOOK).is_file()
    names = REQUIRED_SOURCE_FILES + ((S6_WORKBOOK,) if include_s6 else ())
    workbooks = [workbook_path(source, name) for name in names]
    if not include_s6:
        options = " or ".join(workbook_names(S6_WORKBOOK))
        print(f"Skipping Fig. S6: {options} not found in {source}.", flush=True)
    scripts = root / "scripts"
    results = root / "results"
    figures = root / "figures"
    results.mkdir(exist_ok=True)
    figures.mkdir(exist_ok=True)
    source_hashes = {path.name: sha256(path) for path in workbooks}
    if include_s6:
        # Reject an unknown archive before clearing the previous results.
        s6_stats.identify(source)
    clear_generated_outputs(results, figures)

    run(scripts / "statistics.py", source, results)
    for name in (
        "plot_figure1.py",
        "plot_figure2.py",
        "plot_figure3.py",
        "plot_figure4.py",
        "plot_extended_data.py",
    ):
        run(scripts / name, source, figures)

    if include_s6:
        run(scripts / "plot_figure_s6.py", source, figures)
        s6_stats.run_analysis(source, results)

    final_hashes = {path.name: sha256(path) for path in workbooks}
    if final_hashes != source_hashes:
        changed = sorted(
            name for name in source_hashes if source_hashes[name] != final_hashes[name]
        )
        raise RuntimeError(f"Source-data workbooks changed during analysis: {', '.join(changed)}")
    validation = validate_run(source, results, figures)

    print(f"Source data: {source}")
    print(f"Statistics: {results}")
    print(f"Figures: {figures}")
    print(
        "Validation passed: "
        f"{validation['statistical_rows']} statistical rows and "
        f"{validation['figure_artifacts']} figure artifacts; source SHA-256 hashes unchanged."
    )


if __name__ == "__main__":
    main()
