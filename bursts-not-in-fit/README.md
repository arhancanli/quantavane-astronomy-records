# The missing ordinary matter, counted again with 68 radio bursts that were not in the 2025 fit

Author: Arhan Canli, Quantavane, Dubai (arhan@quantavane.com). 24 December 2026. Preprint, not peer reviewed. Licence: CC BY 4.0.

**The question.** Most of the ordinary matter is thin gas between and around the galaxies. Fast radio bursts count it. Connor et al. (2025, Nature Astronomy 9, 1226) found with 69 bursts that 0.91 of the ordinary matter is such gas. What do bursts say that were not in that fit?

**The answer.** 68 other bursts give, on their own, a share of 1.00 +- 0.12 after a correction with artificial samples, and at least about 0.8 (95 percent). That agrees with 0.91. With these assumptions a share of 0.70 is excluded: of 200 artificial samples with this share none is fitted as high as the real one, and one in the least favourable case. If the part of the host galaxies grows much faster with redshift, the exclusion is weaker.

**How sure is that?** Before the correction the fit gives 1.10 (+0.11, -0.12). The correction comes from assumptions about bursts that are missed and about host galaxies that change with redshift; other assumptions give 0.92 to 1.14, with lower limits from 0.71 to 0.94. A share above 1 is impossible. Such values come from the model and the sample. The strict list of 60 bursts gives 0.94 +- 0.12.

**What is not new.** The message. Fits that join old and new bursts have given it before, for example Liu et al. (arXiv:2506.03536, 124 bursts, share above 0.967). New, as far as we found, is only that the other bursts are kept apart from the first fit.

**What we took back.** Our own first run had an error of 0.06 that was too small, said that the published host part does not fit the new bursts, and gave ratios of probability between shares. None of the three survived a check. rule/CHANGES.md tells why.

## Files
| file | content |
|---|---|
| paper.pdf, paper/ | the note and its LaTeX text |
| data/bursts.csv | all 92 bursts of the list that were not in the fit: values, source, flags, used or not and why |
| data/results.csv | the share by treatment |
| data/samples/*.csv | the fitted shares of the artificial samples, 200 per file |
| data/first_version.csv | the results we took back |
| data/number_pieces.txt | the places in the text that the number check looks at |
| rule/ | the rule (public copy), its checksum, and what was changed after it |
| code/ | the programs |
| logs/ | their output; every number of the text comes from here |
| figures/ | the two figures |

## Columns of data/bursts.csv
| column | meaning |
|---|---|
| name, telescope | name of the burst (without "FRB"), telescope |
| redshift, dispersion | redshift of the host galaxy; observed dispersion measure, pc per cubic cm |
| ra, dec, l, b | place in the sky, degrees (J2000; Galactic) |
| disc_ne2001, disc_ne2025 | dispersion of the disc of the Milky Way in two models, computed with mwprop 2.0.5 to 30 kpc |
| search_limit | largest dispersion assumed to be searched for |
| host_probability | probability of the host galaxy where one is printed |
| source_arxiv | arXiv number of the paper(s) the values were read in; "list only": we have the values only from the compiled list arXiv:2612.27077 |
| flags | clusters in front, Andromeda, radio source, single line, small-host sample |
| used | 1: one of the 68 |
| strict | 1: one of the strict list of 60 |
| public_before_2025_fit_was_posted | 1: public in July or August 2024 |
| reason_if_not_used | why it is left out |

Two sources in one field: the redshift is from the first, the dispersion from the second. For 20240209A the redshift is from arXiv:2410.23336 and the dispersion from the table of arXiv:2608.11296. The choice of bursts, their places and the telescope names follow the compiled list of Konietzka et al. (arXiv:2612.27077).

data/results.csv: key, label, number of bursts, share (median), 16, 84 and 5 percent marks, chance below 0.70, below 0.80 and above 1. These are fits before the correction.

data/samples: median, 16, 84 and 5 percent marks of the share for each artificial sample. The names give the case and the true share in percent (full_70: all losses and growth, true share 0.70). code/mock_samples.py lists the cases.

## Run it again
Python 3 with numpy, scipy, astropy and matplotlib, and a C compiler.

    python code/check_numbers.py            compares the text with the results (needs nothing else)
    python code/correction.py               the correction, from data/samples and logs/fits.log
    python code/figures.py                  the figures

The fits need the program share_fit.c, which this line builds: `python -c "import sys; sys.path.insert(0,'code'); import share_common; share_common.build()"`. Then:

    python code/run_fits.py 40000           all fits of the real bursts, steps as used here (about 10 minutes)
    python code/mock_samples.py full_90     200 artificial samples of one case (about 2 minutes)
    python code/first_fit.py free "the 68"  the second program; also: printed, direct, places
    python code/printed_errors.py 200       the published distribution with its printed errors

Fits with the simulated gas, the artificial samples, the 59 bursts of the 2025 fit and `printed` need two files of Connor et al.: tng_params_new.npy and frbsample_connor0924.csv from https://github.com/liamconnor/frb_baryon_connor2024. We do not copy them, because the licence file of that repository is empty. Put them into a folder external/ beside code/. The random walks have fixed starting numbers; other machines may differ in the third digit.

## Sources and thanks
Bursts: the papers named in data/bursts.csv. Milky Way: NE2001 and NE2025 through mwprop (Ocker and Cordes 2024, 2026). The work was done with the help of Claude (Anthropic), an AI system, as stated in the paper.
