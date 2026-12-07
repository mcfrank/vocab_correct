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
    month_totals.csv        child_id, age_month, n_child, n_child_lexicon, n_other,
                            n_other_lexicon                   all tokens / tokens in the lexicon
    manifest.json           how the export was made

Lemma for a token: its lemma column if that is in the lexicon; otherwise the most common
CHILDES stem for its surface form, if that is in the lexicon; otherwise none.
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


def export(tokens, out, lexicon, forms, child="child_id", age_days="age_days",
           speaker="speaker", target="KCHI", adults=("FEM", "MAL"), word="word", lemma=None):
    child_n = collections.Counter()     # (child, month, lemma)
    other_n = collections.Counter()     # (child, lemma, is_adult)
    totals = collections.defaultdict(lambda: [0, 0, 0, 0])
    n_rows = n_skipped = 0
    with open(tokens, newline="") as f:
        for r in csv.DictReader(f):
            n_rows += 1
            try:
                month = int(float(r[age_days]) / 30.44)
            except (TypeError, ValueError):
                n_skipped += 1
                continue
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
            else:
                other_n[(kid, lem, r[speaker] in adults)] += 1

    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "child_lemma_counts.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["child_id", "age_month", "lemma", "n"])
        w.writerows([*k, n] for k, n in sorted(child_n.items()))
    with open(os.path.join(out, "other_lemma_counts.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["child_id", "lemma", "n_adult", "n_other"])
        for kid, lem in sorted({k[:2] for k in other_n}):
            w.writerow([kid, lem, other_n[(kid, lem, True)], other_n[(kid, lem, False)]])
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
        lemma_column_used=lemma is not None, target_child_value=target, adult_values=list(adults))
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
    a = ap.parse_args()
    manifest = export(a.tokens, a.out, load_lexicon(a.lexicon), load_forms(a.forms),
                      child=a.child, age_days=a.age_days, speaker=a.speaker,
                      target=a.target_child_value, adults=tuple(a.adult_values.split(",")),
                      word=a.word, lemma=a.lemma)
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
