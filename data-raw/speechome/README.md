# Speechome word births

*Drafted with Claude Fable 5.2; not yet reviewed by a human.*

`roy_2015_words.csv`: 679 words produced by the Human Speechome Project child, with the
age in months at first production (`aoa`, rounded to 2 decimals) and the category the
authors assigned (`cdi_cat`). Family names are placeholders in the source
(`child_name`, `mother_name`, ...).

- Source: the "Dataset" page of the Word Birth Browser,
  https://mcfrank.quarto.pub/word-birth-browser/data.html (Roy et al. 2015), read on
  2026-12-07. Three of the source's 13 columns are kept.
- How it got here: the page's own download could not be read from this session, so the
  three columns were read out of the page and written to this file. A checksum computed
  in the page over the same text matches the file (13,566 characters, 679 rows).
- Used by `scripts/13_speechome_path.R`.
