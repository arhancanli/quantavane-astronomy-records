# The 111 periodic quasars of Graham et al. (2015) do not, as a group, follow their published curves in later data

In 2015 Graham and colleagues listed 111 quasars whose light seemed to rise and fall regularly, as candidates for pairs of giant black holes. We read the published curve of each from their figure 8 and compared it with later measurements by Gaia (2014 to 2020) and ZTF (to October 2025).

**Result.** As a group the quasars do not follow these curves. A steady wave of the published size can be real in fewer than about 15 per cent of them (95 per cent confidence), one of half that size in fewer than about 30 per cent.

**What it is not.** It does not say that these quasars have no black hole pairs. Pairs whose light is weaker *and* irregular are not tested at all. Nothing is said about any single quasar, and no limit is given on gravitational waves.

**Not new.** The general conclusion was reached before by El-Badry, Hogg and Rix (arXiv:2509.10601), Foustoul et al. (arXiv:2505.06656), Wu (doi:10.5281/zenodo.24580702), Mathur (doi:10.5281/zenodo.25107144) and Jadamba (doi:10.5281/zenodo.25369904) for other lists or with other methods. New are the published curves of all 111 as a table, the test of these curves to October 2025, and limits for clocks that are not steady. Our limits are not tighter than theirs.

**Main doubts.** The published periods are known only roughly, so that a third of real clocks would be out of step with their own curve after 2020; most of the power comes from 2014 to 2020. The limits rest on simulated flicker. One ZTF filter was used, and only 47 of the 105 comparison quasars have ZTF data. Both programs were written with the same AI system: they are independent in method, not in authorship.

Preprint, not peer reviewed. Nobody outside has checked it yet.

## Files
- `paper.pdf`; source and figures in `paper_source/`
- `data/published_curves.csv`: **the table of the 111 curves** (period, date of maximum, half amplitude; two readings)
- `data/` other tables: averaged light curves, a summary for each quasar, forecasts. All columns are explained in `data/COLUMNS.md`
- `results/`: scores, made-up classes, controls, blind test
- `rules/`: the rule of the first program and that of the blind test
- `recompute.py`: computes the numbers of the paper from the tables
- `check_numbers.py`: compares every number in the text with them
- `make_figures.py`: draws the figures again
- `programs/code/` (first program), `programs/check2/` (check program `ref1` to `ref7`, and `second.py`, a simple cross-check that belongs to the first)

## Quick check
`python check_numbers.py` needs Python 3 and numpy and takes a few seconds. It goes from the averaged light curves and the published curves to the answer of the first program, and from the scores to the answer of the check program. `python make_figures.py` also needs matplotlib.

## Full run
The programs in `programs/` are the ones that were used, with local paths shortened and a few working words replaced. They expect a folder `data/` next to `code/` and `check2/`, and are started from there (`python code/NAME.py`). They cannot run from these files alone. You also need:
- figure 8 of arXiv:1507.07603 as picture files (not given here, it belongs to its authors). `bhp_digit.py` reads the curves and the old points, with the axis limits in `bhp_axes.txt`; `ref1_digit.py` is the second reading
- Gaia DR4 epoch photometry for the source numbers in `lightcurve_summary.csv` and ZTF light curves for the object numbers (`bhp_gaia.py`, `bhp_fetch.py`; the small helper for Gaia archive queries, `tapr`, is not included)

Order: `bhp_digit`, `bhp_eval controls`, `bhp_mix controls`, `bhp_stars`, `bhp_stars2`, `bhp_sim 10`, `bhp_gate` (opens the candidates only if the controls pass), `bhp_sim2 6`, `bhp_extra GZ`. Check program: `ref1` to `ref7` in this order (`ref3_blind.py measure`, then `open`).

Known irregularities: the line of `second.py` is missing in the log of the opening program; it was run by hand three minutes later with unchanged code. The controls with ordinary quasars were made when ZTF data for 47 of them had arrived. The rule had to be changed twice before the opening (one filter; two stages) because the ZTF archive was slow, and one control was replaced after it had failed.

## Sources and licence
Gaia DR4 (ESA/Gaia/DPAC); ZTF through the NASA/IPAC Infrared Science Archive; the candidate table of Graham et al. 2015 through VizieR (J/MNRAS/453/1562); Milliquas (Flesch 2023). The full acknowledgements are in the paper. Our text, tables and code: CC BY 4.0. The work was done with the help of an AI system, as stated in the paper.
