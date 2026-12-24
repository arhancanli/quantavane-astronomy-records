# The hint of methane on TRAPPIST-1 e fades with fifteen more Webb transits

Arhan Canli, Quantavane, 24 December 2026. Preprint, not peer reviewed. Start with `paper.pdf`.

## In plain words
TRAPPIST-1 e is a rocky planet at a distance from its star where water could be liquid. Nobody has shown yet that it has air. In 2023 the Webb telescope watched it cross its star four times. The team found a weak preference for air of nitrogen and methane, and called it "at best, a hint". Fifteen more crossings have been watched since.

- We measured how strongly the pattern of methane shows, where 1 means air with 6 per cent methane at 1.5 bar and 0 means no sign of it. The four old crossings give 0.44 +- 0.16. The fifteen new ones give -0.14 +- 0.14. The hint has faded with more data.
- All 19 together give -0.01 +- 0.13 and exclude that air at about 5 sigma (3.7 in the weakest of eight versions). A combined spectrum published by others agrees. A table of single visits by another author excludes it less strongly, at 1.7 sigma, or 2.9 without a visit with a flare.
- Clear nitrogen air with at least 1 per cent methane at 0.3 bar or more, or at least 6 per cent at 0.03 bar or more, is excluded at 3 sigma in every version we tried (at 250 K).
- **The planet may still have air.** Thin air, air under high clouds or haze, air of pure nitrogen or oxygen, and thick nitrogen with traces of methane are all possible. The best models of the 2025 paper were of that last kind, and we do not firmly exclude them.
- We see no carbon dioxide, but our three fits do not agree well enough to claim a limit.
- Why old and new crossings differ (about 2.7 times the error) we do not know. The star may have changed, or it is chance.

These visits had been combined before, by M. Waqas and T. Hidayat (18 visits, 24 November 2026) and by D. Jimenez Alba (all 19, 10 December 2026). The analysis of the team that planned the observations is still to come. Our test was not blind. The paper says what went wrong on the way.

## Files
- `paper.pdf`, `tex/`, `figures/`: the paper and its sources
- `tables/`: all numbers; `COLUMNS.md` explains every column
- `rules/`: the two rules as they were written before the runs, with their hashes. `RULE.md` belongs to fits 1 and 2, `RULE3.md` to fit 3. "Referee" in it means the critical check with the third program, made within this project; "lane" means the work with fits 1 and 2.
- `programs/check_numbers.py`: compares the numbers of the text with the tables; needs only Python 3
- `programs/make_tables.py`, `programs/figures.py`: tables from `results/`, figures from `tables/`
- `programs/other_reduction.py`: our pattern on the published spectra of Waqas and Hidayat; needs their four files
- `programs/fit1/`, `fit2/`, `fit3/`: the three programs as they were run. Only the paths were shortened, so their hashes differ from those in the rules. `fit2/` holds its three states, `rocky_second.py` is the last. Order for fit 1: `rocky_s3.py`, `rocky_extract.py` (loads 22 GB, one file at a time), `rocky_lc.py`, `rocky_main.py`; for fit 3: `ry3_fit.py`, `ry3_run.py`, `ry3_cmp.py`, `ry3_map.py`. They expect the line lists of HITRAN (hitran.org), which we may not pass on, in `data/hitran/`, and the table of Agol et al. 2024 in `data/agol/`.
- `results/`: output of fit 3 and of the comparison, from which the tables are made
- `logs/`: what the programs printed. `fit1_main.log` still has the errors that were too small and the pressures above 1 bar that cannot be seen; the paper replaces both.

## Data
Observations of the NASA/ESA/CSA James Webb Space Telescope, programmes 1331, 6456, 9256 and 12492, from the Mikulski Archive for Space Telescopes (doi:10.17909/rxgd-dk83 for the first three).

Licence: CC BY 4.0. The work was done with the help of an AI system, as stated in the paper.
