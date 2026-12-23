from unittest import TestCase
from unittest.mock import Mock

import pandas as pd

from scripts.fig3_source import _pooled_table


class PooledSheetTests(TestCase):
    def test_sheet_names(self):
        for sheets in (["Fig.3I"], ["Fig.3L_pooled"], ["Fig.3L_pooled", "Fig.3I"]):
            with self.subTest(sheets=sheets):
                book = Mock(sheet_names=["Fig.3L", *sheets])
                book.parse.return_value = pd.DataFrame({"count": [1, 2]})
                table = _pooled_table(book)
                self.assertEqual(table.attrs["source_sheet"], sheets[0])
                book.parse.assert_any_call(sheets[0], header=3)

    def test_missing_summary(self):
        with self.assertRaisesRegex(ValueError, "summary sheet"):
            _pooled_table(Mock(sheet_names=["Fig.3L"]))

    def test_conflicting_summaries(self):
        book = Mock(sheet_names=["Fig.3I", "Fig.3L_pooled"])
        book.parse.side_effect = [pd.DataFrame({"count": [n]}) for n in (1, 2)]
        with self.assertRaisesRegex(ValueError, "Conflicting summaries"):
            _pooled_table(book)
