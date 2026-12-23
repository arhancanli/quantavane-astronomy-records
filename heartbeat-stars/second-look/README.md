# Second inspection and further checks of version 3

- `RULE_V3.md`, `RULE_V3.sha`: what had to hold for a star to stay in class A, written before any picture was drawn (folder names in it are working folders).
- `look3.py`: draws the blind pages: no model is drawn or used. `pages/`: the seven pages and two pages with larger pictures (`zoom3.py`).
- `marks_pass1.txt`, `marks_final.txt`: one letter per panel, 1 to 210 (y clear, e clear with dips, m doubtful, n no pulse near phase 0), with their checksums from before the key was opened. `key3.json`: the key. `openkey3.py`: the count.
- `heat3.py`, `heat3.json`: light and heat of the companion against a tide, for all 97 inspected stars.
- `three3.py`, `three3.json`: the tests of A2, A57 and A58. `fig3stars.py`: their single passages.
- `catalogue_v2.csv`: the table of version 2.

The programs need the light curves, which `../code/hb_test.py` downloads into `data/lc`, the list of `../code/prep.py` and `../code/rank.py` in `data`, and `paper/stars.json` from `../code/analyse.py`. The marks were given by an AI system (Claude), not by a person.
