# How often would noise alone pass? Files for the count behind the James Webb hints in K2-18 b, TOI-270 d and TOI-732 c

These files belong to `paper.pdf`: "How often would noise alone pass? Counting false alarms behind the mid-infrared hints in K2-18 b, TOI-270 d and TOI-732 c" (A. Canli, 24 December 2026, preprint, not peer reviewed).

## In short

The James Webb Space Telescope saw faint wiggles in the light of three distant planets. One possible reading for K2-18 b is dimethyl sulfide (DMS), a gas that on Earth is mostly made by living things. For all three planets, searches through many molecules found several that fit. We counted how often pure measurement noise would look just as convincing.

| question | chance |
|---|---|
| DMS in K2-18 b, chosen beforehand (as its authors did) | 0.0004 to 0.0005 |
| any of 16 gases of the 2025 paper does as well | 0.003 |
| any of 156 molecules does as well | 0.023 to 0.025 |
| any of the 661 molecules that have been tried (extrapolated) | 0.05 to 0.07 |
| the best molecule on all three planets together | 0.0003 and 0.0007 (two programs) |
| the same without K2-18 b | 0.004 to 0.009 |
| the same, as the best three of ten planets | 0.01 to 0.03 |
| the same, if the error bars are 20 or 30 per cent too small | 0.019, or 0.054 to 0.059 |

Noise of the quoted size alone is an unlikely explanation, if the error bars are right.

## What this does not say

- It does not say that DMS or life is there, and not that they are absent.
- "Not noise" can be another gas, haze, or a fault of the instrument or of the data reduction.
- Two of the three planets have been reduced by one team only. This is the weakest point.
- Several controls were missed. They are listed in Section 2.6 of the paper, and what went wrong or was changed in Section 9.

## A test for anyone

A second visit to TOI-270 d is planned for 14 February 2027. `rule/PREDICTION_TOI-270d.md` says, before the visit, what the same count should give if the hint is real and if it is noise.

## Check the numbers

`python check_numbers.py` works out 131 numbers of the paper again from the tables and compares them with the text (plain Python 3, no extra packages, about ten seconds). The remaining numbers, such as those of the controls, stand in `results/`.

## Files

| place | content |
|---|---|
| `paper.pdf`, `tex/` | the paper, its source and its figures |
| `check_numbers.py` | the check of the numbers |
| `tables/` | the digitised spectra, all results for real and artificial spectra (`COLUMNS.md` explains every column) |
| `rule/` | the frozen rule, the rule with its amendment, the note written when the hidden DMS value was opened, the prediction |
| `programs/A`, `programs/B`, `programs/C` | the three programs |
| `programs/D` | a further program that checks Section 8 (the second visit to TOI-270 d); its output is `results/program_D_section_8.log` |
| `results/` | what the programs printed |

SHA-256 of the frozen texts: `RULE_1_frozen.md` begins 21434ef2, `RULE_2_with_amendment.md` begins 479e0953, `PREDICTION_TOI-270d.md` begins 41dae124.

## Running the programs

Python 3 with numpy, scipy and matplotlib (and pymupdf to read the drawings in the papers). Every program runs as plain `python programs/A/NAME.py`. First fetch what we may not pass on:

1. line lists: `zsh programs/A/life_hitran.sh` (HITRAN),
2. vapour spectra: `python programs/A/life_nist.py`, then `life_nist2.py` (NIST WebBook, with pauses, about an hour),
3. the DMS curve: save arXiv 2504.12267 as `programs/refs/2504.12267.pdf`, run `life_fig3.py`, then `life_cal.py 0.01`; for program B put the NIST chart of DMS (CAS 75-18-3) into `programs/B/lab/75183_0.jdx`.
4. only for the comparison of reductions (`programs/B/ref_noise.py`, `ref_noise2.py`): `cd programs; python A/life_luque.py` fetches the three spectra from the record of Luque et al.

Then for example `python programs/A/life_run.py K2-18b A 4000 101` (artificial spectra of case A, about three minutes) and `python programs/A/life_real.py K2-18b open` (the real ones); `python programs/B/ref_life.py K2-18b gas 2000`; `python programs/C/life_second.py linear open`. In the programs the cases are called A quoted noise, B flat truth, C errors enlarged to fit, D/D15/D45 neighbours correlated by 0.30/0.15/0.45, E12/E13 errors 20/30 per cent larger.

## Sources and licences

- Spectra: read by us from the drawings in Madhusudhan et al. 2025 (arXiv:2504.12267), Holmberg et al. 2026 (2607.00950), Rigby et al. 2025 (2512.15844) and Binet et al. 2026 (2609.05264). They belong to those teams; please cite them. Their own files are better than our readings.
- `programs/data/table4_270d.csv`: published ln B values from Table 4 of Holmberg et al. 2026.
- Cross sections: HITRAN (hitran.org) and NIST Chemistry WebBook (webbook.nist.gov). Not included, because we may not pass them on.
- The three reductions of K2-18 b by Luque et al. 2025 are at doi:10.5281/zenodo.15685551. Not included.
- Our own tables, texts and programs: Creative Commons Attribution 4.0 (CC BY 4.0).

The work was done with the help of an AI system, as stated in the paper.
