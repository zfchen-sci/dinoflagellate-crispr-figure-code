from collections.abc import Iterable
from pathlib import Path


S1_WORKBOOK = "Source_Data_Supplementary_Figure_S1.xlsx"
S2_WORKBOOK = "Source_Data_Supplementary_Figure_S2.xlsx"
S6_WORKBOOK = "Source_Data_Supplementary_Figure_S6.xlsx"


def workbook_names(name: str) -> tuple[str, ...]:
    if "_Supplementary_" in name or "_Supplemental_" in name:
        return (
            name.replace("_Supplementary_", "_Supplemental_"),
            name.replace("_Supplemental_", "_Supplementary_"),
        )
    return (name,)


def workbook_path(folder: Path, name: str) -> Path:
    paths = [folder / candidate for candidate in workbook_names(name)]
    found = [path for path in paths if path.is_file()]
    if not found:
        return folder / name
    if len(found) == 2 and found[0].read_bytes() != found[1].read_bytes():
        raise ValueError(f"Conflicting workbooks: {found[0]} and {found[1]}")
    return found[0]


def missing_workbooks(folder: Path, names: Iterable[str]) -> list[str]:
    return [
        " or ".join(workbook_names(name))
        for name in names if not workbook_path(folder, name).is_file()
    ]
