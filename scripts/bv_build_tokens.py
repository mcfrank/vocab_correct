"""Build the token table for export_babyview_counts.py from the BabyView transcripts.

Adapted from tolerance-principle/docs/babyview/02_build_tokens.py. Differences: pseudonyms
from an earlier build are kept (--key), children with no birth date in demogs.csv get an
estimated one (--estimate-birth) or are dropped, and only the columns the count export
needs are written.

Run on ccn2, where the protected transcripts live. Everything this writes stays in --work
(a private directory); only --work/export/cdi_items.csv (pseudonymised CDI answers) and
what export_babyview_counts.py writes are meant to leave the cluster.

Steps
  1. Read the merged, spaCy-parsed transcript (one row per spaCy token): the 2026.1
     release by default, or --transcript (for example a 2026.2 table with a checker's
     score column, which --keep-cols carries through to tokens.csv).
  2. Child = video_id prefix (S00xxxxxx); recording date = second field of video_id.
     Age in days = recording date - date_birth_rounded (demogs.csv; DOB is rounded to the
     1st or 15th, so ages are accurate to about +/- 1 week). With --estimate-birth, a
     child with no birth date gets one from their CDIs: each administration implies
     completion date - (age in months + offset) months, and the child's estimate is the
     median of these. The offset (true age minus the whole-month age webCDI reports) is
     the mean over administrations of children whose birth date is known.
  3. Keep children with a CDI, >= --min-words non-punctuation tokens (all speakers) and at
     least one recording with an age.
  4. Pseudonyms (bv01, bv02, ...): children in --key keep theirs; new children get the
     next free numbers in random order. The key stays in --work/id_key.csv.
  5. Write tokens.csv for the export script and the pseudonymised CDI items.

Needs --work/cdi_items_raw.csv and cdi_admins_raw.csv (scripts/bv_cdi_items.R).
Birth dates, estimated or not, are never written out.

Usage
  python bv_build_tokens.py --work /data2/mcfrank/vocab_correct/v2 \
      --key /data2/mcfrank/tp_babyview/id_key.csv
"""

import argparse
import json
import os

DAYS_PER_MONTH = 30.4375
BV = "/ccn2a/dataset/babyview"
TRANSCRIPT = f"{BV}/2026.1/outputs/merged_transcripts_parsed.csv"
DEMOGS = f"{BV}/demogs.csv"


def assign_ids(keep, old, order):
    """Pseudonyms for the children in `keep`.

    old: {subject: "bvNN"} from an earlier build; those children keep their pseudonym and
    no old pseudonym is reused. order: the new children, in the (random) order in which
    they get the next free numbers. Returns {subject: pseudonym} for `keep` only.
    """
    used = max((int(c[2:]) for c in old.values()), default=0)
    new = [s for s in order if s in keep and s not in old]
    ids = {s: old[s] for s in keep if s in old}
    ids.update({s: f"bv{used + i + 1:02d}" for i, s in enumerate(new)})
    return ids


def month_offset(pairs):
    """Mean of (true age in months - age in whole months as reported by webCDI).

    pairs: (age in days at completion, reported age in months), one per administration
    of a child whose birth date is known.
    """
    return sum(d / DAYS_PER_MONTH - m for d, m in pairs) / len(pairs)


def estimate_birth_day(admins, offset):
    """Birth day number for one child from their CDI administrations.

    admins: (completion day number, reported age in months). Each implies a birth day,
    completion - (age + offset) months; returns the median, rounded to a whole day.
    """
    est = sorted(day - (m + offset) * DAYS_PER_MONTH for day, m in admins)
    n = len(est)
    return round((est[(n - 1) // 2] + est[n // 2]) / 2)


def main():
    import numpy as np
    import pandas as pd

    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--key", default=None, help="id_key.csv of an earlier build")
    ap.add_argument("--min-words", type=int, default=0)
    ap.add_argument("--estimate-birth", action="store_true",
                    help="estimate missing birth dates from CDI age and completion date")
    ap.add_argument("--seed", type=int, default=20261130)
    ap.add_argument("--transcript", default=TRANSCRIPT, help="parsed transcript table")
    ap.add_argument("--keep-cols", default="",
                    help="comma-separated extra columns to copy to tokens.csv (e.g. kchi_score)")
    a = ap.parse_args()
    out = os.path.join(a.work, "export")
    os.makedirs(out, exist_ok=True)

    extra = [c for c in a.keep_cols.split(",") if c]
    cols = ["video_id", "speaker", "spacy_token_text", "spacy_token_lemma", "spacy_is_punct"]
    t = pd.read_csv(a.transcript, usecols=cols + extra, dtype=str)
    t = t[t.spacy_is_punct.str.lower() != "true"].copy()
    parts = t.video_id.str.split("_", expand=True)
    t["subject_id"] = parts[0]
    t["rec_date"] = pd.to_datetime(parts[1], errors="coerce")

    d = pd.read_csv(DEMOGS, encoding="utf-8-sig")
    d = d[d.date_birth_rounded.notna()]
    dob = dict(zip(d.subject_id.str.lstrip("S").astype(int),
                   pd.to_datetime(d.date_birth_rounded)))
    t["subject_num"] = t.subject_id.str.lstrip("S").astype(int)

    cdi_items = pd.read_csv(os.path.join(a.work, "cdi_items_raw.csv"), dtype={"value": str})
    cdi_admins = pd.read_csv(os.path.join(a.work, "cdi_admins_raw.csv"))

    est = {}
    est_summary = None
    if a.estimate_birth:
        ad = cdi_admins.assign(day=pd.to_datetime(cdi_admins.completed_date).map(
            lambda x: x.toordinal()))
        known = ad[ad.subject_num.isin(dob)]
        true_day = known.subject_num.map(lambda s: dob[s].toordinal())
        offset = month_offset(list(zip(known.day - true_day, known.age_month)))
        by_child = {s: list(zip(g.day, g.age_month)) for s, g in ad.groupby("subject_num")}
        # error of the same estimate for children whose birth date is known
        err = [estimate_birth_day(v, offset) - dob[s].toordinal()
               for s, v in by_child.items() if s in dob]
        est = {s: pd.Timestamp.fromordinal(estimate_birth_day(v, offset))
               for s, v in by_child.items() if s not in dob}
        dob.update(est)
        est_summary = dict(
            month_offset=round(offset, 3),
            n_admins_calibration=int(len(known)),
            n_children_calibration=len(err),
            abs_error_days_known_children=dict(
                median=float(np.median(np.abs(err))),
                p90=float(np.quantile(np.abs(err), 0.9)), max=int(np.max(np.abs(err)))),
            mean_error_days_known_children=round(float(np.mean(err)), 2),
            n_admins_per_estimated_child=sorted(len(by_child[s]) for s in est),
        )
    t["age_days"] = (t.rec_date - t.subject_num.map(dob)).dt.days

    per = t.groupby("subject_num").agg(n_words_all=("speaker", "size"),
                                       age_na=("age_days", lambda s: s.isna().mean()))
    per["has_cdi"] = per.index.isin(cdi_admins.subject_num)
    ok = per.has_cdi & (per.n_words_all >= a.min_words)
    keep = set(int(s) for s in per[ok & (per.age_na < 1)].index)

    old = {}
    if a.key:
        k = pd.read_csv(a.key)
        old = dict(zip(k.subject_num.astype(int), k.child_id))
    rng = np.random.default_rng(a.seed)
    order = [int(s) for s in rng.permutation(sorted(keep))]
    m = assign_ids(keep, old, order)
    key = {**old, **m}
    pd.DataFrame({"subject_num": list(key), "child_id": list(key.values())}).sort_values(
        "child_id").to_csv(os.path.join(a.work, "id_key.csv"), index=False)

    tk = t[t.subject_num.isin(keep) & t.age_days.notna()].copy()
    tk["child_id"] = tk.subject_num.map(m)
    tk["age_days"] = tk.age_days.astype(int)
    tk[["child_id", "age_days", "speaker", "spacy_token_text", "spacy_token_lemma", *extra]].to_csv(
        os.path.join(a.work, "tokens.csv"), index=False)

    ci = cdi_items[cdi_items.subject_num.isin(keep)].copy()
    ci.insert(0, "child_id", ci.subject_num.map(m))
    ci.drop(columns="subject_num").to_csv(os.path.join(out, "cdi_items.csv"), index=False)

    kept = per.loc[sorted(keep)]
    summary = dict(
        n_children_transcripts=int(len(per)),
        n_children_cdi_export=int(cdi_admins.subject_num.nunique()),
        n_children_with_cdi_and_transcripts=int(per.has_cdi.sum()),
        n_children_dropped_no_ages=int((ok & (per.age_na == 1)).sum()),
        n_children_selected=len(keep),
        n_children_with_old_pseudonym=int(sum(s in old for s in keep)),
        children_with_estimated_birth=sorted(m[s] for s in est if s in keep),
        birth_estimate=est_summary,
        n_cdi_admins_selected=int(cdi_admins.subject_num.isin(keep).sum()),
        min_words=a.min_words, transcript=a.transcript, kept_columns=extra,
        n_tokens_written=int(len(tk)),
        words_all_sorted_selected=sorted(kept.n_words_all.astype(int).tolist()),
        frac_tokens_missing_age_selected=float(
            t[t.subject_num.isin(keep)].age_days.isna().mean()),
    )
    json.dump(summary, open(os.path.join(a.work, "build_summary.json"), "w"), indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
