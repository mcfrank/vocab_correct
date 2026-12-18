"""Turn protected transcripts into aggregate lemma counts that are safe to share.

Run this where the transcripts live (ccn2). It reads a token-level table and writes only
counts of lemmas from the public lexicon (data/lexicon.csv), which contains no proper
names. No utterance, recording, date, or word outside the lexicon is written; the finest
grain is child by month of age.

Input: a CSV with one row per word token (e.g. the tokens.csv that
tolerance-principle/docs/babyview/02_build_tokens.py writes). Standard library only.

Example
    python export_babyview_counts.py tokens.csv --out export/ \
        --lexicon lexicon.csv --forms childes_form_stem.csv \
        --child child_id --age-days age_days --speaker speaker --target-child-value KCHI \
        --adult-values FEM,MAL --word spacy_token_text --lemma spacy_token_lemma

Output (CSV, in --out)
    child_lemma_counts.csv  child_id, age_month, lemma, n     tokens labelled as the target child
    other_lemma_counts.csv  child_id, lemma, n_adult, n_other everyone else, split into adult
                            speakers and the rest (other children, unknown)
    other_month_lemma_counts.csv  child_id, age_month, lemma, n_adult, n_other
                            the same, by month of age (sums to other_lemma_counts.csv)
    month_totals.csv        child_id, age_month, n_child, n_child_lexicon, n_other,
                            n_other_lexicon                   all tokens / tokens in the lexicon
    manifest.json           how the export was made

Lemma for a token: its lemma column if that is in the lexicon; otherwise the most common
CHILDES stem for its surface form, if that is in the lexicon; otherwise none.

With --joins (data-raw/token_joins.csv: `forms`, space-separated surface forms, and
`lemma`), a run of consecutive tokens that spells one of the listed items is counted as
one token of that lemma ("uh oh" -> uhoh, "ice cream" -> icecream), and a single listed
form takes the listed lemma whatever the lemma column says ("glasses" -> glasses). The
tokens of a run must share child, age in days and speaker (and --utterance, if given);
hyphen tokens between them are skipped; the longest run wins. Rows are assumed to be in
transcript order. A joined child token is unjudged if any piece is, and otherwise has the
lowest score of its pieces. manifest.json counts the joins per lemma.

With --score (a 0-100 column saying how sure a checker is that the target child said a
child-labelled token; empty when the token was not judged), child_lemma_counts.csv keeps
n and adds n_unjudged and one column per score band, named by the band's lower edge:
with the default --bands 20,50,80 these are n_s0 (score < 20), n_s20, n_s50 and n_s80
(score >= 80). The added columns sum to n.
"""

import argparse
import collections
import csv
import json
import os


def load_lexicon(path):
    """Lemmas that may be exported: non-proper lemmas plus anything a CDI item maps to."""
    with open(path, newline="") as f:
        return {r["lemma"] for r in csv.DictReader(f)
                if r["proper"].upper() != "TRUE" or r["on_form"].upper() == "TRUE"}


def load_forms(path):
    """Surface form -> most frequent stem."""
    best = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            form, n = r["form"].replace("–", "-"), int(r["n"])
            if form not in best or n > best[form][1]:
                best[form] = (r["stem"].replace("–", "-"), n)
    return {form: stem for form, (stem, _) in best.items()}


def resolve(lemma, form, lexicon, forms):
    """The lexicon lemma for a token, or None."""
    if lemma in lexicon:
        return lemma
    stem = forms.get(form)
    return stem if stem in lexicon else None


def load_joins(path, lexicon):
    """{tuple of surface forms: lemma} for the joins whose lemma is in the lexicon."""
    with open(path, newline="") as f:
        return {tuple(r["forms"].lower().split()): r["lemma"] for r in csv.DictReader(f)
                if r["lemma"] in lexicon}


def joined(rows, joins, word, same):
    """Group consecutive rows that spell a listed item.

    rows: an iterable of dicts in transcript order. joins: from load_joins(). same: the
    columns a run's rows must share. Yields (pieces, lemma, n_rows): `pieces` is the list
    of rows counted as one token (hyphen rows inside a run are dropped), `lemma` the
    listed lemma, or None for an ordinary single row, and `n_rows` the rows used up.
    """
    longest = max((len(k) for k in joins), default=1)
    rows = iter(rows)
    buf = []

    def fill(n):
        while len(buf) < n:
            r = next(rows, None)
            if r is None:
                return
            buf.append(r)

    form = lambda r: (r[word] or "").lower().strip()
    while True:
        fill(2 * longest)
        if not buf:
            return
        key = [buf[0][c] for c in same]
        run, used, best = [], 0, None       # rows of the run so far; rows consumed; best match
        for i, r in enumerate(buf):
            if [r[c] for c in same] != key:
                break
            if form(r) == "-" and run:
                continue
            run.append(r)
            if tuple(form(x) for x in run) in joins:
                best = (list(run), i + 1)
            if len(run) == longest:
                break
        if best:
            pieces, used = best
            yield pieces, joins[tuple(form(x) for x in pieces)], used
            del buf[:used]
        else:
            yield [buf.pop(0)], None, 1


def band_names(bands):
    """Column names for unjudged tokens and each score band."""
    return ["n_unjudged"] + ["n_s%g" % b for b in (0, *bands)]


def band_of(score, bands):
    """Index into band_names(): 0 if the score is empty, else 1 + the band it falls in."""
    if score is None or str(score).strip() == "":
        return 0
    return 1 + sum(float(score) >= b for b in bands)


def export(tokens, out, lexicon, forms, child="child_id", age_days="age_days",
           speaker="speaker", target="KCHI", adults=("FEM", "MAL"), word="word", lemma=None,
           score=None, bands=(20, 50, 80), joins=None, utterance=None):
    child_n = collections.Counter()     # (child, month, lemma)
    child_b = collections.Counter()     # (child, month, lemma, band index), with score only
    other_n = collections.Counter()     # (child, lemma, is_adult)
    other_m = collections.Counter()     # (child, month, lemma, is_adult)
    totals = collections.defaultdict(lambda: [0, 0, 0, 0])
    n_rows = n_skipped = 0
    n_joined = collections.Counter()    # lemma -> tokens made by a join
    same = [child, age_days, speaker] + ([utterance] if utterance else [])
    with open(tokens, newline="") as f:
        for pieces, joined_lemma, used in joined(csv.DictReader(f), joins or {}, word, same):
            r = pieces[0]
            n_rows += used
            try:
                month = int(float(r[age_days]) / 30.44)
            except (TypeError, ValueError):
                n_skipped += used
                continue
            if joined_lemma:
                lem = joined_lemma
                n_joined[lem] += 1
            else:
                form = (r[word] or "").lower().strip()
                lem = (r[lemma] or "").lower().strip() if lemma else form
                lem = resolve(lem, form, lexicon, forms)
            kid, is_child = r[child], r[speaker] == target
            tot = totals[(kid, month)]
            tot[0 if is_child else 2] += 1
            if lem is None:
                continue
            tot[1 if is_child else 3] += 1
            if is_child:
                child_n[(kid, month, lem)] += 1
                if score:
                    band = min(band_of(x[score], bands) for x in pieces)   # 0 = unjudged
                    child_b[(kid, month, lem, band)] += 1
            else:
                other_n[(kid, lem, r[speaker] in adults)] += 1
                other_m[(kid, month, lem, r[speaker] in adults)] += 1

    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "child_lemma_counts.csv"), "w", newline="") as f:
        w = csv.writer(f)
        names = band_names(bands) if score else []
        w.writerow(["child_id", "age_month", "lemma", "n", *names])
        w.writerows([*k, n, *(child_b[(*k, j)] for j in range(len(names)))]
                    for k, n in sorted(child_n.items()))
    with open(os.path.join(out, "other_lemma_counts.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["child_id", "lemma", "n_adult", "n_other"])
        for kid, lem in sorted({k[:2] for k in other_n}):
            w.writerow([kid, lem, other_n[(kid, lem, True)], other_n[(kid, lem, False)]])
    with open(os.path.join(out, "other_month_lemma_counts.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["child_id", "age_month", "lemma", "n_adult", "n_other"])
        for k in sorted({k[:3] for k in other_m}):
            w.writerow([*k, other_m[(*k, True)], other_m[(*k, False)]])
    with open(os.path.join(out, "month_totals.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["child_id", "age_month", "n_child", "n_child_lexicon", "n_other",
                    "n_other_lexicon"])
        w.writerows([*k, *v] for k, v in sorted(totals.items()))

    exported = {k[2] for k in child_n} | {k[1] for k in other_n}
    manifest = dict(
        n_token_rows=n_rows, n_rows_without_age=n_skipped,
        n_children=len({k[0] for k in totals}),
        n_child_tokens=sum(v[0] for v in totals.values()),
        n_child_tokens_lexicon=sum(v[1] for v in totals.values()),
        n_other_tokens=sum(v[2] for v in totals.values()),
        n_other_tokens_lexicon=sum(v[3] for v in totals.values()),
        n_lemmas_exported=len(exported), all_lemmas_in_lexicon=exported <= lexicon,
        lemma_column_used=lemma is not None, target_child_value=target, adult_values=list(adults),
        tokens_made_by_joins=dict(sorted(n_joined.items())))
    if score:
        manifest.update(score_column=score, score_bands=list(bands),
                        n_child_tokens_lexicon_by_band={
                            name: sum(n for k, n in child_b.items() if k[3] == j)
                            for j, name in enumerate(band_names(bands))})
    with open(os.path.join(out, "manifest.json"), "w") as f:
        json.dump(manifest, f, indent=2)
    return manifest


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("tokens")
    ap.add_argument("--out", required=True)
    ap.add_argument("--lexicon", required=True)
    ap.add_argument("--forms", required=True)
    ap.add_argument("--child", default="child_id")
    ap.add_argument("--age-days", default="age_days")
    ap.add_argument("--speaker", default="speaker")
    ap.add_argument("--target-child-value", default="KCHI")
    ap.add_argument("--adult-values", default="FEM,MAL")
    ap.add_argument("--word", default="word")
    ap.add_argument("--lemma", default=None)
    ap.add_argument("--score", default=None, help="0-100 score column for child-labelled tokens")
    ap.add_argument("--bands", default="20,50,80", help="lower edges of the score bands above 0")
    ap.add_argument("--joins", default=None, help="token_joins.csv: runs of tokens counted as one lemma")
    ap.add_argument("--utterance", default=None, help="utterance id column; a join stays within it")
    a = ap.parse_args()
    lexicon = load_lexicon(a.lexicon)
    manifest = export(a.tokens, a.out, lexicon, load_forms(a.forms),
                      joins=load_joins(a.joins, lexicon) if a.joins else None, utterance=a.utterance,
                      child=a.child, age_days=a.age_days, speaker=a.speaker,
                      target=a.target_child_value, adults=tuple(a.adult_values.split(",")),
                      word=a.word, lemma=a.lemma, score=a.score,
                      bands=tuple(float(b) for b in a.bands.split(",")))
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
