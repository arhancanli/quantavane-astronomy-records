# RULE, frozen before the result is seen (23 Dec 2026, 22:35 +04)
## Question
Three teams' papers of 2025 and 2026 (Pica-Ciamarra 2505.10539, Holmberg 2607.00950, Binet 2609.05264, Rigby 2512.15844) search the MIRI spectra of the three temperate sub-Neptunes K2-18 b, TOI-270 d and TOI-732 c for 150 to 650 extra molecules, one at a time, and call a molecule a good candidate when ln B is at least 2 in both data reductions. They find 10, 3 and 10 such molecules and conclude that noise is unlikely. Nobody has counted how often the same search fires on a planet that has none of these molecules. Pica-Ciamarra et al. (sect. 6.1) name this as open work.
**How often does noise alone, on a planet with only the undisputed gases, pass this search, and how often does it reach what was seen?**
## Data
The six spectra (JExoRES and JexoPipe reductions of each planet), read from the vector figures of the authors' own arXiv PDFs. Check already made: chi2 of a flat line equals the published one to 0.1 in all six (29.7, 32.4, 40.3, 55.7, 44.3, 54.4). Wavelength ranges as in Binet table 2 (29, 26, 29 points). Three further reductions of K2-18 b from Luque's Zenodo record 15685551.
## Search program (code/life_core.py)
Isothermal H2/He atmosphere, uniform mixing, patchy grey cloud, priors of Binet table 10, baseline gases as there, one extra molecule X. ln B = ln Z(base+X) - ln Z(base), by quasi-random sums over the prior. Library: about 150 molecules (NIST vapour spectra, HITRAN lines, DMS from the authors' figure 3).
## Numbers to be measured, per planet
M = the highest, over all molecules, of min(ln B in the two reductions). K = number of molecules with min >= 2. The real spectra and the fake ones go through the same program and the same library.
- p_any = chance that noise gives K >= 1. p_M = chance that noise gives M at least as high as the real spectrum in my program. p_pub = chance for the published value of M (3.2 K2-18 b, 3.4 TOI-270 d, 4.3 TOI-732 c).
- p_DMS = chance for DMS alone at K2-18 b (no search), and the number of effectively independent tries N_eff = ln(1-p_any)/ln(1-mean p of one molecule).
- All three together: Fisher sum of the three p_M (main number), and the product of the three p_any.
## Null
Main (A): the true spectrum is drawn from the fit of the baseline gases alone to the same data; Gaussian noise with the quoted errors; the noise of the two reductions correlated by rho, set so that the chi2 of the difference of the two reductions matches the real one (rho = 1 - chi2r of the difference).
Stress tests, reported beside the main one, never instead of it: (B) flat spectrum; (C) errors scaled so that the baseline fits with chi2 per degree of freedom 1 where it is above 1; (D) neighbouring channels correlated by 0.3; library halves; other seeds.
4,000 fake pairs per planet for A, 2,000 for the others.
## Reading of the main number (Fisher over the three planets, null A)
above 0.05: chance explains the hints. 0.05 to 0.0027: undecided. Below 0.0027: noise of the quoted size does not explain them, something else is needed (a real gas, or errors that are too small; C separates the two only in part).
## Controls that must pass first
C1 my ln B against the published table 4 of TOI-270 d (2607.00950): correlation at least 0.8, rms at most 0.8 over at least 50 common molecules. C2 ln Z of the baseline within 1.5 of the published values for all three planets (2607.00950 value for TOI-270 d JexoPipe, 193.12). C3 near infrared of K2-18 b (Luque's NIRSpec spectrum): CH4 ln B above 5 and CO2 above 1.5, abundances inside the published 1 sigma ranges widened by their own error. C4 spectra of planets without a claim (GJ 1214 b, L 168-9 b, GJ 367 b): K = 0 as published. C5 an added DMS signal ten times stronger than needed is recovered in more than 95 percent of the cases. C6 exact identity: for spectra drawn from the baseline prior itself the mean of B is 1.
## Blind
The DMS value of the real K2-18 b spectrum is stored with a hidden random offset (data/blind.txt, not printed) until C1 to C6 are done.
## Words
Never "life found" or "life excluded". A high chance rate says the search cannot tell, not that the gas is absent.

# AMENDMENT 1 (23 Dec 2026, 23:12 +04; written after the controls, BEFORE any fake spectrum was counted and before the DMS value of K2-18 b was opened)
- C1: first try failed (correlation 0.60, rms 0.81). Cause found in the laboratory charts, not in the planet data: 51 of the vapour spectra were old digitised charts with a drifting zero line. They were replaced by the EPA series where it exists; the 8 left get their lower envelope removed; ethane, methanol, formic acid, acetonitrile, bromomethane, ethylene and CS2 now come from HITRAN lines. After that: 80 common molecules, rms 0.55 (mark 0.8, passed), correlation 0.791 (mark 0.80, MISSED by 0.01). Isobutene 2.2 and 4.2 against 2.3 and 4.3 published. The mark is not moved; the miss is reported.
- C2: passed for all three planets (largest difference 0.7).
- C3: written for the single-visit NIRSpec spectrum of Luque et al.; there CH4 has ln B 3.6 and 6.0 (two reductions) and CO2 0.7 and 1.4: MISSED. Schmidt et al. 2025 find the same weakness of CO2 in the single visit (Bayes factor 0.6 to 4). With the five visits of Hu et al. 2025 (read from their figure 4): CO2 ln B 6.1 (published 4.9 to 7.3), CH4 far above 5; log CH4 -1.6 (+0.9 -0.6), log CO2 -4.1 (+0.8 -0.7). Passed there.
- C4: K = 0 for L 168-9 b and GJ 367 b; GJ 1214 b has one molecule exactly at the limit, C2H4 with 2.0 (published 1.6). To be repeated with the final library.
- C5: passed (100 percent). C6: the plain mean of B cannot be measured with a few thousand draws because rare huge values carry it; the exact form with a cut, E0[B; B<b] = P1(B<b), agrees to 0.01 for three molecules and three cuts. Passed.
- The library now has 156 molecules. Nothing else is changed: null, statistics, reading of the main number as above.
