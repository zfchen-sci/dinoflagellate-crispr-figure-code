from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from run_all import resolve_source
from scripts.source_files import S1_WORKBOOK, S2_WORKBOOK, S6_WORKBOOK, workbook_path


class SourceFileTests(TestCase):
    def test_input_names(self):
        for labels in product(("Supplemental", "Supplementary"), repeat=3):
            with self.subTest(labels=labels), TemporaryDirectory() as tmp:
                folder = Path(tmp)
                for n in range(1, 5):
                    (folder / f"Source_Data_Figure_{n}.xlsx").touch()
                for n, label, name in zip((1, 2, 6), labels, (S1_WORKBOOK, S2_WORKBOOK, S6_WORKBOOK)):
                    path = folder / f"Source_Data_{label}_Figure_S{n}.xlsx"
                    path.touch()
                    self.assertEqual(workbook_path(folder, name), path)
                self.assertEqual(resolve_source(folder, folder, require_s6=True), folder.resolve())

    def test_optional_s6(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for n in range(1, 5):
                (folder / f"Source_Data_Figure_{n}.xlsx").touch()
            for name in (S1_WORKBOOK, S2_WORKBOOK):
                (folder / name).touch()
            self.assertEqual(resolve_source(folder, folder), folder.resolve())
            with self.assertRaises(FileNotFoundError):
                resolve_source(folder, folder, require_s6=True)

    def test_duplicate_inputs(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            first = folder / "Source_Data_Supplemental_Figure_S1.xlsx"
            second = folder / "Source_Data_Supplementary_Figure_S1.xlsx"
            first.write_bytes(b"data")
            second.write_bytes(b"data")
            self.assertEqual(workbook_path(folder, S1_WORKBOOK), first)
            second.write_bytes(b"test")
            with self.assertRaisesRegex(ValueError, "Conflicting workbooks"):
                workbook_path(folder, S1_WORKBOOK)
