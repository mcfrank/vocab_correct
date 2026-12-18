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

    def test_other_counts_by_month_add_up(self):
        by_month = read(os.path.join(self.out, "other_month_lemma_counts.csv"))
        pooled = read(os.path.join(self.out, "other_lemma_counts.csv"))
        for col in ("n_adult", "n_other"):
            for r in pooled:
                self.assertEqual(sum(int(m[col]) for m in by_month
                                     if (m["child_id"], m["lemma"]) == (r["child_id"], r["lemma"])),
                                 int(r[col]))
        self.assertEqual({m["age_month"] for m in by_month}, {"20"})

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


class JoinTest(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        p = lambda n: os.path.join(self.d, n)
        write(p("lex.csv"), ["lemma", "proper", "on_form"],
              [[w, "FALSE", "TRUE"] for w in ["uhoh", "oh", "uh", "icecream", "ice", "cream",
                                               "glass", "glasses", "cockadoodledoo", "doo"]])
        write(p("forms.csv"), ["form", "stem", "n"], [["glasses", "glass", 9]])
        write(p("joins.csv"), ["forms", "lemma", "note"],
              [["uh oh", "uhoh", ""], ["ice cream", "icecream", ""], ["glasses", "glasses", ""],
               ["cock a doodle doo", "cockadoodledoo", ""], ["night night", "nightnight", ""]])
        k = lambda word, lemma, score, who="KCHI", day=610: ["bv01", day, who, word, lemma, score]
        write(p("tok.csv"), ["child_id", "age_days", "speaker", "word", "lemma", "kchi_score"],
              [k("Uh", "uh", "90"), k("-", "-", "90"), k("oh", "oh", "30"),      # joined, lowest score
               k("oh", "oh", "90"),                                               # on its own
               k("ice", "ice", "90"), k("cream", "cream", ""),                    # joined, unjudged
               k("ice", "ice", "90"), k("cream", "cream", "90", who="FEM"),       # two speakers: not joined
               k("glasses", "glass", "90"),                                       # single form
               k("cock", "cock", "90"), k("a", "a", "90"), k("doodle", "doodle", "90"),
               k("doo", "doo", "90"),                                             # four pieces
               k("uh", "uh", "90"), k("oh", "oh", "90", day=640)])                # two days: not joined
        lex = ex.load_lexicon(p("lex.csv"))
        self.joins = ex.load_joins(p("joins.csv"), lex)
        self.m = ex.export(p("tok.csv"), p("out"), lex, ex.load_forms(p("forms.csv")), lemma="lemma",
                           score="kchi_score", joins=self.joins)
        self.rows = {(r["age_month"], r["lemma"]): r for r in read(os.path.join(p("out"), "child_lemma_counts.csv"))}

    def test_joins_dropped_when_lemma_not_in_lexicon(self):
        self.assertNotIn(("night", "night"), self.joins)

    def test_runs_are_one_token(self):
        n = {k: int(r["n"]) for k, r in self.rows.items()}
        self.assertEqual(n, {("20", "uhoh"): 1, ("20", "oh"): 1, ("20", "icecream"): 1, ("20", "ice"): 1,
                             ("20", "glasses"): 1, ("20", "cockadoodledoo"): 1, ("20", "uh"): 1,
                             ("21", "oh"): 1})
        self.assertEqual(self.m["tokens_made_by_joins"],
                         {"cockadoodledoo": 1, "glasses": 1, "icecream": 1, "uhoh": 1})

    def test_score_of_a_joined_token(self):
        self.assertEqual(self.rows[("20", "uhoh")]["n_s20"], "1")       # lowest of 90 and 30
        self.assertEqual(self.rows[("20", "icecream")]["n_unjudged"], "1")

    def test_rows_counted(self):
        self.assertEqual(self.m["n_token_rows"], 15)
        other = read(os.path.join(self.d, "out", "other_lemma_counts.csv"))
        self.assertEqual([(r["lemma"], r["n_adult"]) for r in other], [("cream", "1")])


if __name__ == "__main__":
    unittest.main()
