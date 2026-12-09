"""Tests for scripts/export_babyview_counts.py on a synthetic token table.

Run from the project root: python3 -m unittest tests/test_export.py
"""
import csv
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import export_babyview_counts as ex


def write(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


class ExportTest(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        p = lambda n: os.path.join(self.d, n)
        write(p("lex.csv"), ["lemma", "proper", "on_form"],
              [["dog", "FALSE", "TRUE"], ["be", "FALSE", "TRUE"], ["run", "FALSE", "FALSE"],
               ["sam", "TRUE", "FALSE"], ["mommy", "TRUE", "TRUE"]])
        write(p("forms.csv"), ["form", "stem", "n"],
              [["dogs", "dog", 9], ["is", "be", 50], ["is", "it", 2], ["ran", "run", 5]])
        write(p("tok.csv"), ["child_id", "age_days", "speaker", "word", "lemma"],
              [["bv01", 610, "KCHI", "Dogs", "dog"],      # month 20
               ["bv01", 610, "KCHI", "is", "IS"],         # bad lemma -> form map -> be
               ["bv01", 610, "KCHI", "Sam", "sam"],       # proper name: dropped
               ["bv01", 640, "KCHI", "dog", "dog"],       # month 21
               ["bv01", 610, "FEM", "ran", "run"],
               ["bv01", 610, "FEM", "mommy", "mommy"],    # proper but on the form: kept
               ["bv01", 610, "OCH", "run", "run"],
               ["bv01", 610, "MAL", "zzz", "zzz"],        # not in lexicon
               ["bv01", "", "KCHI", "dog", "dog"]])       # no age: skipped
        self.m = ex.export(p("tok.csv"), p("out"), ex.load_lexicon(p("lex.csv")),
                           ex.load_forms(p("forms.csv")), lemma="lemma")
        self.out = p("out")

    def test_child_counts(self):
        rows = read(os.path.join(self.out, "child_lemma_counts.csv"))
        got = {(r["age_month"], r["lemma"]): int(r["n"]) for r in rows}
        self.assertEqual(got, {("20", "dog"): 1, ("20", "be"): 1, ("21", "dog"): 1})

    def test_other_counts_split_adults(self):
        rows = {r["lemma"]: r for r in read(os.path.join(self.out, "other_lemma_counts.csv"))}
        self.assertEqual((rows["run"]["n_adult"], rows["run"]["n_other"]), ("1", "1"))
        self.assertEqual(rows["mommy"]["n_adult"], "1")
        self.assertNotIn("zzz", rows)

    def test_totals_and_manifest(self):
        rows = {r["age_month"]: r for r in read(os.path.join(self.out, "month_totals.csv"))}
        self.assertEqual((rows["20"]["n_child"], rows["20"]["n_child_lexicon"]), ("3", "2"))
        self.assertEqual((rows["20"]["n_other"], rows["20"]["n_other_lexicon"]), ("4", "3"))
        self.assertEqual(self.m["n_rows_without_age"], 1)
        self.assertTrue(self.m["all_lemmas_in_lexicon"])

    def test_no_proper_name_leaves(self):
        text = "".join(open(os.path.join(self.out, f)).read() for f in os.listdir(self.out))
        self.assertNotIn("sam", text)


class ScoreBandTest(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        p = lambda n: os.path.join(self.d, n)
        write(p("lex.csv"), ["lemma", "proper", "on_form"], [["dog", "FALSE", "TRUE"]])
        write(p("forms.csv"), ["form", "stem", "n"], [["dogs", "dog", 9]])
        write(p("tok.csv"), ["child_id", "age_days", "speaker", "word", "lemma", "kchi_score"],
              [["bv01", 610, "KCHI", "dog", "dog", "0"],
               ["bv01", 610, "KCHI", "dog", "dog", "19.9"],
               ["bv01", 610, "KCHI", "dog", "dog", "20"],
               ["bv01", 610, "KCHI", "dog", "dog", "50"],
               ["bv01", 610, "KCHI", "dog", "dog", "100"],
               ["bv01", 610, "KCHI", "dog", "dog", "95"],
               ["bv01", 610, "KCHI", "dog", "dog", ""],      # not judged
               ["bv01", 610, "FEM", "dog", "dog", ""]])
        self.m = ex.export(p("tok.csv"), p("out"), ex.load_lexicon(p("lex.csv")),
                           ex.load_forms(p("forms.csv")), lemma="lemma", score="kchi_score")
        self.rows = read(os.path.join(p("out"), "child_lemma_counts.csv"))

    def test_bands(self):
        r = self.rows[0]
        got = [int(r[c]) for c in ["n", "n_unjudged", "n_s0", "n_s20", "n_s50", "n_s80"]]
        self.assertEqual(got, [7, 1, 2, 1, 1, 2])
        self.assertEqual(self.m["n_child_tokens_lexicon_by_band"]["n_s80"], 2)

    def test_band_of(self):
        self.assertEqual([ex.band_of(x, (20, 50, 80)) for x in ["", None, "0", 49, 80]],
                         [0, 0, 1, 2, 4])
        self.assertEqual(ex.band_names((50,)), ["n_unjudged", "n_s0", "n_s50"])


if __name__ == "__main__":
    unittest.main()
