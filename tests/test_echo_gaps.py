"""Tests for scripts/bv_echo_gaps.py on a synthetic token table.

Run from the project root: python3 -m unittest tests/test_echo_gaps.py
"""
import csv
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import bv_echo_gaps as eg

COLS = ["video_id", "token_id", "speaker", "spacy_token_text", "spacy_token_lemma",
        "spacy_is_punct", "part", "kchi_score"]


def write(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


class GapFunctionTest(unittest.TestCase):
    def test_before_is_strict_and_latest(self):
        self.assertEqual(eg.gap_before([1.0, 4.0, 9.0], 6.0), 2.0)
        self.assertEqual(eg.gap_before([1.0, 4.0], 4.0), 3.0)     # a tie is not "before"
        self.assertIsNone(eg.gap_before([4.0], 3.0))
        self.assertIsNone(eg.gap_before([], 3.0))

    def test_after_is_strict_and_earliest(self):
        self.assertEqual(eg.gap_after([1.0, 4.0, 9.0], 3.0), 1.0)
        self.assertEqual(eg.gap_after([4.0, 9.0], 4.0), 5.0)
        self.assertIsNone(eg.gap_after([4.0], 5.0))


class RunTest(unittest.TestCase):
    def setUp(self):
        d = tempfile.mkdtemp()
        p = lambda n: os.path.join(d, n)
        write(p("lex.csv"), ["lemma", "proper", "on_form"],
              [["dog", "FALSE", "TRUE"], ["run", "FALSE", "FALSE"]])
        write(p("forms.csv"), ["form", "stem", "n"], [["dogs", "dog", 9]])
        rows = [  # video, token, speaker, text, lemma, punct, part, score; time below
            ["v1", 1, "FEM", "dog", "dog", "False", "a", ""],       # t = 10
            ["v1", 2, "OCH", "Dogs", "xx", "False", "a", ""],       # t = 13, maps to dog
            ["v1", 3, "KCHI", "dog", "dog", "False", "a", 90],      # t = 14: accepted
            ["v1", 4, "MAL", "dog", "dog", "False", "a", ""],       # t = 20
            ["v1", 5, "KCHI", "dog", "dog", "False", "a", 10],      # t = 21: rejected
            ["v1", 6, "KCHI", "run", "run", "False", "a", 60],      # t = 22: no model at all
            ["v1", 7, "KCHI", "zzz", "zzz", "False", "a", 99],      # not in the lexicon
            ["v2", 1, "FEM", "dog", "dog", "False", "a", ""],       # other recording
            ["v1", 1, "FEM", "run", "run", "False", "b", ""],       # other part, same ids
            ["v1", 8, "KCHI", "dog", "dog", "False", "a", 80],      # no time
        ]
        write(p("tok.csv"), COLS, rows)
        times = {("v1", 1): 10, ("v1", 2): 13, ("v1", 3): 14, ("v1", 4): 20, ("v1", 5): 21,
                 ("v1", 6): 22, ("v1", 7): 23, ("v2", 1): 13.5}
        write(p("ta.csv"), ["video_id", "token_id", "token_start_time"],
              [[*k, v] for k, v in times.items()] + [["v1", 8, ""]])
        write(p("tb.csv"), ["video_id", "token_id", "token_start_time"], [["v1", 1, 21]])
        start = eg.read_times(["a=" + p("ta.csv"), "b=" + p("tb.csv")])
        self.s = eg.run(p("tok.csv"), p("out.csv"), start, eg.load_lexicon(p("lex.csv")),
                        eg.load_forms(p("forms.csv")))
        with open(p("out.csv"), newline="") as f:
            self.out = {(r["part"], r["video_id"], r["token_id"]): r for r in csv.DictReader(f)}

    def test_rows_and_columns_kept(self):
        self.assertEqual(len(self.out), 10)
        self.assertEqual(self.out[("a", "v1", "2")]["spacy_token_text"], "Dogs")

    def test_gaps_of_an_accepted_token(self):
        r = self.out[("a", "v1", "3")]
        self.assertEqual((r["pre_gap"], r["post_gap"], r["pre_gap_any"]), ("4.0", "6.0", "1.0"))

    def test_no_model_in_the_recording(self):
        r = self.out[("a", "v1", "6")]      # the adult "run" is in another part
        self.assertEqual((r["pre_gap"], r["post_gap"], r["pre_gap_any"]),
                         (str(eg.NONE),) * 3)

    def test_other_rows_get_no_gap(self):
        for tok in ("1", "5", "7", "8"):    # adult, rejected, off-lexicon, no time
            r = self.out[("a", "v1", tok)]
            self.assertEqual((r["pre_gap"], r["post_gap"], r["pre_gap_any"]), ("", "", ""))

    def test_summary(self):
        self.assertEqual(self.s["accepted_lexicon_tokens"], 2)
        self.assertEqual(self.s["accepted_lexicon_tokens_without_time"], 1)
        self.assertEqual(self.s["accepted_tokens_by_gap"]["pre_gap"]["2-5"], 1)
        self.assertEqual(self.s["accepted_tokens_by_gap"]["pre_gap"]["none"], 1)
        self.assertEqual(self.s["accepted_tokens_by_gap"]["pre_gap_any"]["<2"], 1)


if __name__ == "__main__":
    unittest.main()
