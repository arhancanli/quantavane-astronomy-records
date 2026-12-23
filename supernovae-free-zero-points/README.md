# Supernovae with a free zero point for each survey, as predicted from DESI DR2 and the microwave background, do not ask for a changing dark energy

Does dark energy, the thing that speeds up the expansion of the universe, stay constant or change with time? This is one of the most watched questions of cosmology. Maps of galaxies (DESI), the microwave background and exploding stars (type Ia supernovae) together seem to prefer a change. Part of that preference comes from comparing nearby supernovae, seen by some telescopes, with distant ones, seen by others.

Here supernovae of different surveys are never compared with each other: each of 20 survey codes has its own free zero point of brightness. DESI and the microwave background, without any supernova, then predict 2,882 supernovae (3,010 light curves of Pantheon+ and DES-Dovekie), once with a constant and once with a changing dark energy. The question is which prediction is better.

**Result.** The constant one: ln B = -3.10 (-2.95 and -3.12 with two other programs). The rule was fixed before this number was computed.

**Never quote the number without its parts.** -1.8 comes from the better fit, -1.3 from the fact that the changing model predicts less sharply. Predicting one supernova at a time gives -1.7 +- 1.0. If dark energy is not allowed to cross the value -1 (no "phantom"), the result is 0.0: no preference.

**What it is not.**
- It does not show that dark energy is constant. A weak change (w0 -0.90, wa -0.34) fits as well, and in artificial universes with exactly this change the number is negative in 85 percent of cases. Only the strong change that DESI and the microwave background prefer on their own is disfavoured.
- It does not show that the published lists of supernovae are wrong.
- It is not a new idea. Free zero points for all Pantheon+ surveys were used by Brownsberger and others in 2021, a single telescope by Jones and others in 2019, and many authors have freed the step between near and distant supernovae. The direction of the answer was to be expected from them. New are the predictive score with DESI DR2, its power known beforehand, and DES joined to Pantheon+ in this way.

**Main doubts.**
- The distances of the DES supernovae contain a simulated correction for the faint ones that were missed. Without it DES alone gives only -0.50; with half of it -2.23. With the corrections of both lists switched off the score is +1.28.
- "Survey codes" are not telescopes. Joined by telescope (11 zero points) the number is -3.79, but this was done after the result was known.
- Three published significances of DESI (2.8, 3.8 and 4.2 sigma) do not come back, because a short form of the microwave background data is used here.

Preprint, not peer reviewed. All three programs were written with the same AI system. Nobody outside has checked this work yet.

## Files
- `paper.pdf`, source in `tex/`
- `tables/`: every score, all artificial universes, the 3,010 light curves with a number for each supernova, the 20 survey codes, the points of the figures; meaning of all columns in `COLUMNS.md`
- `tables/compressed_likelihood_codes.csv`: all 3,010 light curves with free zero points in one 33 x 33 table
- `analysis/RULE.md`: the rule, unchanged since it was fixed; `analysis/FROZEN_SHA256.txt`: its hash and those of the programs (`cd analysis; shasum -a 256 -c FROZEN_SHA256.txt`; the last line of that file is the time). The rule speaks of telescopes where it means survey codes, and the time in its title is wrong by 19 minutes; the time in the hash file is right.
- `analysis/code/`: first program (`de1.py`, `final1.py`, `extra1.py`, `power1.py`, `check1.py`) and second program (`de2.py`, `final2.py`)
- `analysis/third/code/`: third program, written later for a critical check (`refl.py`, `r1.py` to `r7.py`)
- `analysis/logs/`, `analysis/third/logs/`: what the programs printed

## Try it in one minute
`python scripts/use_compressed.py` needs only numpy. It gives the chi2 of any flat model of dark energy against the supernovae with free zero points, and as an example the density of matter from supernovae alone, 0.316 +- 0.018. Put your own model into it.

`python scripts/check_numbers.py` compares every number of the paper with the outputs of the programs.

## The main number yourself
Python 3.10 or later with numpy 2, scipy, astropy and matplotlib. `python scripts/get_data.py` fetches the public inputs (about 100 MB) from GitHub and checks them; `python scripts/quick_run.py` then computes ln B with all three programs in about a minute, with slightly coarser settings.

## Full run
One after the other, each a few minutes and under 1 GB of memory:
- `python analysis/code/check1.py pp un3 des5 un31 dov ppfix` (published numbers), `power1.py`, `final1.py`, `final2.py`, `extra1.py`
- `python analysis/third/code/r1.py` ... `r7.py` (`r6.py` and `r7.py` need `data/meta_match.npz`, which `r2.py` writes and which is included)
- `python scripts/paper_numbers.py`, `make_tables.py`, `figures.py`

`camb_ref.py` and `ref_camb.py` made the small reference tables of sound horizons with CAMB; these are included.

## Sources and licence
DESI DR2 (DESI Collaboration 2025) and supernova files from the Cobaya project (github.com/CobayaSampler); DES-Dovekie (github.com/des-science/DES-SN5YR, Popovic and others 2025); Pantheon+ (Scolnic and others 2022, Brout and others 2022); corrected host masses by T. Hoyt (github.com/tjhoyt/panplus_CorrectedLowZ, Hoyt and others 2026); Union3 and Union3.1 (github.com/rubind); microwave background prior of Lodha and others 2026. None of these files is copied here, except names, codes and redshifts of the supernovae. If you use the compressed table, please cite Pantheon+ and DES-Dovekie. Our text and tables: CC BY 4.0. Programs: MIT. The work was done with the help of an AI system, as stated in the paper.
