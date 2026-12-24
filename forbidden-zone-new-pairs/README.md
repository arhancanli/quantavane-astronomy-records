# New black hole pairs and the claimed forbidden zone of masses

When two black holes merge, the pair has a heavier and a lighter one. Two studies said that the lighter one never has between about 44 and 116 suns (Tong et al., Nature 652, 874, 2026; Antonini et al., Nature Astronomy 10, 1049, 2026). The reason would be that the heaviest stars blow themselves apart and leave nothing behind. Here this claim is scored, with its numbers left as published, on pairs that were published after it.

**What is seen.** In 42 new pairs whose heavier hole has 44 suns or more, the lighter hole thins out near the same mass again. The new pairs alone put the edge at **45 suns (39 to 57)**.

**What is not decided.** Whether a forbidden zone or a smooth steep fall lies above the edge. Against the smooth fit that the authors of the claim released themselves the odds for the zone are about 1 to 1. After the new pairs most of the weight of that fit lies on versions in which the lighter mass ends sharply below 50 suns; against those that really go on the zone is undecided as well.

**Withdrawn.** Our rule, written before the new pairs were opened, had used an unfair rival and gave 200 to 1 for the zone (ln odds +5.33) and 6500 to 1 for the spins (+8.78). Both odds are withdrawn. The logs still contain them, or their repaired versions, because nothing was removed.

**Spins.** They change with mass near 48 suns, as claimed. A sharp change beats a smooth one only by about 20 to 1, and the spin model as published fails once pairs of 15 to 28 suns are included.

**What would decide.** How many more pairs would decide cannot be said yet: it hangs on how many pairs with a heavier hole of about 100 suns or more are still to come.

The test was not blind: we had read the LVK's paper on all mergers, old and new together, before the rule was written. Preprint, not peer reviewed. Nobody outside has checked the programs.

## Files
- `paper.pdf`, source in `tex/`
- `data/pairs.csv`: the 107 new pairs above 28 suns, the 42 heavy ones marked (column heavy). Masses in suns, medians and 90 per cent ranges of the samples as published. Columns ln_...: the weight of each pair, the natural logarithm of how much more likely it is in the first model than in the second (averaged over the draws of the fits; the joint odds are not exactly the sum). "zone" = claimed zone, "no_zone" = one power law, "smooth_fit" = the fit with a steep fall released by the authors of the claim, "blind" = spins that ignore the mass
- `data/results_by_model.csv`: ln odds of the zone against each law without a zone; `data/results.json`: all results, read from the logs
- `data/heavy_ln.npz`, `data/first_Z.npz`: ln likelihood of every heavy pair for every draw (second and first program); `data/heavy_ends.npz`: upper end of the lighter mass in each draw of the smooth fit; `data/edge.npz`: the curves of the edge and of the spin change; `data/first_rows.json`: what the first program printed for each pair
- `data/events.json`: the catalogue values used, from gwosc.org. For ten events of 2015 to 2017 the false alarm rate is taken from the GWTC-1 table, because the later table has none
- `data/sources.csv`: address, waveform and rows of each sample file; `data/fits_used.csv`: the released fits with checksums; `data/typed_numbers.csv`: the numbers typed by hand in the paper and where they come from; `data/quotes.csv`: the quotations
- `rule/`: the frozen rule, its three amendments and checksums. `checksums_at_freezing.txt` is the list made at that time on our own computer; it names the program files before their paths were shortened, so the programs here have other checksums
- `logs/`: what each program printed for this note. `logs/before_repair/`: the same with 4000 neighbouring rows per file, which is what the first version rested on
- `code/first`, `code/second`, `code/third`: the three programs. The third was written for a last check and found that the forecast of further pairs (`code/second/ahead.py`, `need.py`) rests on heavier masses that the new pairs do not show. All were written with the same AI system, so they are separate but not independent

## Quick check (numpy, matplotlib; Python 3.12 or later; seconds)
`python code/check_paper.py` reads the logs again, computes the main odds again from the stored values, and compares every number of the paper with the files. `python code/collect.py`, `python code/make_numbers.py` and `python code/figures.py` make the results, the numbers and the figures again.

## Full run (also h5py; about an hour of computing)
1. `python code/fetch.py fits`, `python code/fetch.py injections`, `python code/fetch.py samples`: reads about 2 GB from Zenodo into `work/` (or the folder named in FZ_WORK). The samples and fits are not part of this package
2. First program: `open_new.py` (main statistics and edge), `rows_check.py` (neighbouring rows), `fall.py` (steep fall; `fall.py sims` for simulated catalogues), `spinedge.py`, `robust.py`, `old_control.py`; `sims.py G 80 101`, `sims.py N 80 202` and `power.py` (catalogues made before opening); `tables_only.py new` (the crude version whose +11.4 is an artefact)
3. Second program: `score_new.py 4000`, `edge.py`, `laws.py`, `fall.py 2500`, `spin.py 4000 0`, `spin.py 4000 1.9`, `spin_sensitivity.py`, `ahead.py 60 3000` (further pairs with the heavier masses of the old fit), `need.py 40 600`, `robust.py 1500`, `one_law.py 32 1000`
4. Third program: `main.py`, `ends.py make`, `forecast.py 40 1500 pairs` (further pairs with heavier masses like those seen) and, as a control, `forecast.py 20 1500 law`

## Sources
Catalogue: Gravitational Wave Open Science Center (gwosc.org), a service of the LIGO Scientific Collaboration, the Virgo Collaboration and KAGRA. Samples: Zenodo records 6513631 (GWTC-2.1), 8177023 (GWTC-3), 17014085 (GWTC-4.0), 20348005 and 20348006 (GWTC-5.0), 24406113 (GWTC-6.0). Injections: 22286580. Fits of the claim: 18222409. Population fits of the LVK: 25102420. All are CC BY 4.0. Licence of our text, tables and programs: CC BY 4.0. The work was done with the help of an AI system, as stated in the paper.
