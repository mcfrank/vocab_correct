"""Imitation proxy: how long before (and after) a child-labelled token another speaker said
the same lemma in the same recording.

Run this where the transcripts live (ccn2). It reads the protected token table and writes
a copy of it, in the same protected place, with three added columns for child-labelled
tokens that a checker accepted (score >= --min-score) and whose lemma is in the lexicon:

    pre_gap      seconds since the latest earlier token of the same lemma by an adult
    post_gap     seconds until the earliest later token of the same lemma by an adult
    pre_gap_any  as pre_gap, for any speaker other than the target child

A gap is NONE (9999) when there is no such token in the recording, and empty for every
other row. The copy then goes through bv_build_tokens.py (--keep-cols) and
export_babyview_counts.py (--score pre_gap --bands 2,5,10,30), so only lemma counts by
child, month and gap band leave the cluster. Standard library only.

Lemmas are matched after the same mapping the count export uses (resolve()). Times are
token start times, joined by part, recording and token id from the tables given with
--times; tokens without a time are counted in the printed summary and get no gap.

Example
    python3 bv_echo_gaps.py tokens_judged.csv --out tokens_judged_gaps.csv \
        --times 2026.1=fixed_2026.1.csv --times new=fixed_new.csv \
        --lexicon lexicon.csv --forms childes_form_stem.csv
"""

import argparse
import bisect
import collections
import csv
import json
import sys

from export_babyview_counts import load_forms, load_lexicon, resolve

NONE = 9999
GAPS = ["pre_gap", "post_gap", "pre_gap_any"]


def gap_before(times, t):
    """Seconds from the latest element of sorted `times` strictly before t to t, or None."""
    i = bisect.bisect_left(times, t)
    return t - times[i - 1] if i > 0 else None


def gap_after(times, t):
    """Seconds from t to the earliest element of sorted `times` strictly after t, or None."""
    i = bisect.bisect_right(times, t)
    return times[i] - t if i < len(times) else None


def fmt(gap):
    return NONE if gap is None else round(gap, 2)


def read_times(specs):
    """(part, video_id, token_id) -> start time in seconds."""
    start = {}
    for spec in specs:
        part, path = spec.split("=", 1)
        with open(path, newline="") as f:
            for r in csv.DictReader(f):
                try:
                    start[(part, r["video_id"], r["token_id"])] = float(r["token_start_time"])
                except ValueError:
                    pass
    return start


def lemma_of(r, lexicon, forms):
    form = (r["spacy_token_text"] or "").lower().strip()
    return resolve((r["spacy_token_lemma"] or "").lower().strip(), form, lexicon, forms)


def run(tokens, out, start, lexicon, forms, target="KCHI", adults=("FEM", "MAL"),
        min_score=50.0):
    adult = collections.defaultdict(list)    # (part, video, lemma) -> start times
    anyone = collections.defaultdict(list)
    s = collections.Counter()
    with open(tokens, newline="") as f:
        for r in csv.DictReader(f):
            s["rows"] += 1
            if r["spacy_is_punct"].lower() == "true" or r["speaker"] == target:
                continue
            lem = lemma_of(r, lexicon, forms)
            t = start.get((r["part"], r["video_id"], r["token_id"]))
            if lem is None:
                continue
            if t is None:
                s["other_lexicon_tokens_without_time"] += 1
                continue
            s["other_lexicon_tokens"] += 1
            anyone[(r["part"], r["video_id"], lem)].append(t)
            if r["speaker"] in adults:
                adult[(r["part"], r["video_id"], lem)].append(t)
    for d in (adult, anyone):
        for v in d.values():
            v.sort()

    bands = collections.Counter()
    edges = (2, 5, 10, 30)
    with open(tokens, newline="") as f, open(out, "w", newline="") as g:
        rd = csv.DictReader(f)
        w = csv.DictWriter(g, fieldnames=[*rd.fieldnames, *GAPS])
        w.writeheader()
        for r in rd:
            r.update(dict.fromkeys(GAPS, ""))
            if (r["speaker"] == target and r["spacy_is_punct"].lower() != "true"
                    and r["kchi_score"].strip() != "" and float(r["kchi_score"]) >= min_score):
                lem = lemma_of(r, lexicon, forms)
                t = start.get((r["part"], r["video_id"], r["token_id"]))
                if lem is not None and t is None:
                    s["accepted_lexicon_tokens_without_time"] += 1
                elif lem is not None:
                    s["accepted_lexicon_tokens"] += 1
                    key = (r["part"], r["video_id"], lem)
                    gaps = dict(pre_gap=gap_before(adult.get(key, []), t),
                                post_gap=gap_after(adult.get(key, []), t),
                                pre_gap_any=gap_before(anyone.get(key, []), t))
                    for name, gap in gaps.items():
                        r[name] = fmt(gap)
                        b = "none" if gap is None else sum(gap >= e for e in edges)
                        bands[(name, b)] += 1
            w.writerow(r)
    labels = ["<2", "2-5", "5-10", "10-30", ">=30"]
    summary = dict(s, min_score=min_score, band_edges_seconds=list(edges),
                   accepted_tokens_by_gap={
                       name: {**{lab: bands[(name, j)] for j, lab in enumerate(labels)},
                              "none": bands[(name, "none")]} for name in GAPS})
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("tokens")
    ap.add_argument("--out", required=True)
    ap.add_argument("--times", action="append", required=True, help="part=path, repeatable")
    ap.add_argument("--lexicon", required=True)
    ap.add_argument("--forms", required=True)
    ap.add_argument("--target-child-value", default="KCHI")
    ap.add_argument("--adult-values", default="FEM,MAL")
    ap.add_argument("--min-score", type=float, default=50.0)
    a = ap.parse_args()
    csv.field_size_limit(sys.maxsize)
    start = read_times(a.times)
    summary = run(a.tokens, a.out, start, load_lexicon(a.lexicon), load_forms(a.forms),
                  target=a.target_child_value, adults=tuple(a.adult_values.split(",")),
                  min_score=a.min_score)
    summary["tokens_with_time"] = len(start)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
