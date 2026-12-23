# Red giant tips and the axion-electron coupling: a distance check with Gaia DR4 parallaxes of 31 globular clusters

Author: Arhan Canli, Quantavane, Dubai (arhan@quantavane.com). 24 December 2026. Preprint, not peer reviewed. Licence: CC BY 4.0.

**The question.** Axions that couple to electrons would cool the cores of red giants, and the brightest giants of a globular cluster would then be brighter than standard theory says. In the largest recent study (Gontcharov et al. 2026, arXiv:2608.04801) they are a little fainter instead. Is this a matter of the distances of the clusters, and which limit follows with distances from Gaia DR4?

**The answer.** DR4 parallaxes of 31 globular clusters agree with the published distances to about 0.03 mag. With them the brightest giants are 0.05 +- 0.07 mag fainter than standard cooling: no sign of extra cooling, and no decision whether the small deficit is real. If theory and the zero point of the bolometric magnitudes are uncertain by 0.04 mag each, the axion-electron coupling is below 1.2e-13 (95 percent), or 1.0 to 1.4e-13 over the choices we tried.

**What is not new.** This is not a record. Limits of 0.95, 0.81 and 0.64e-13 are in print; they rest on the errors that their authors state, and nothing here says that they are wrong. The magnitudes of the tips are those of Gontcharov et al. and were not measured again. New is the check of the distances with DR4.

**What to know before use.**
- After the official correction the DR4 parallaxes keep a common offset. We take +2.5 +- 2 microarcseconds from ten tracers. This is a judgement; data/limits_by_offset.csv gives the limit for other values.
- One cluster, NGC 6366, changes the answer of our own rule. Results are given with 27 clusters (the rule) and with the 24 that have a tip.
- Some decisions were made after the data had been seen. rule/AMENDMENTS.md lists them all with their times, together with the controls that were missed.

## Files
| file | content |
|---|---|
| paper.pdf, paper/ | the paper and its LaTeX text |
| data/table_clusters.csv | the 31 clusters: DR4 parallaxes, errors, distances, published distances, tips |
| data/limits_by_choice.csv | limits for each choice of clusters, distance scale, errors and statistics |
| data/limits_by_offset.csv, limits_by_error.csv | limits against the common parallax offset and against the common error |
| data/omega_cen.csv | omega Centauri alone, against its distance |
| data/scale_shift.csv | shift of the distance scale for each set of clusters |
| data/offset_tracers.csv, clouds.csv, quasars.csv | what is left after the parallax correction, by tracer, by field in the Magellanic Clouds, by quasar field |
| data/stars_used.csv.gz | Gaia DR4 numbers of all stars used (in_cluster_region 1: cluster, 0: ring around it) |
| data/clusters.csv, tips.csv, lf.json, plx_dr3.csv, plx_dr4.csv, plx_dr4_program2.csv | inputs and results that the programs exchange |
| rule/ | the rule written before the DR4 parallaxes were seen, its checksum, the later changes |
| code/, logs/, figures/ | programs, their output, figures |

## Columns of data/table_clusters.csv
| column | meaning |
|---|---|
| ngc, other_name | names |
| ra, dec | centre, degrees |
| e_bv | reddening E(B-V) of Gontcharov et al. |
| stars | stars used in the cluster region |
| parallax_dr4, e_stat, e_total | parallax after the official correction, microarcseconds; statistical error; error with 5 (local) and 2 (common) added in quadrature. The offset of 2.5 is NOT taken off here |
| parallax_dr4_program2 | the same from the second program |
| median_effective_wavenumber | colour of the stars as used by Gaia, 1/micrometre |
| parallax_dr3, e_stat_dr3 | the same from DR3, with its own correction |
| distance_dr4, e_distance_dr4 | 1/(parallax - 2.5), kpc, with the total error |
| distance_isochrone, distance_mean_BV21 with e_ | published distances, kpc: Gontcharov et al. 2026; Baumgardt and Vasiliev 2021 |
| tip_mbol, tip_e_faint, tip_e_bright | bolometric magnitude of the tip, on the isochrone distance, and its errors (Gontcharov et al., stars that vary included) |
| tip_predicted, metallicity_mh | prediction of standard theory and metallicity [M/H] (Gontcharov et al.) |
| use | tip and distance; distance (hot flasher); distance, BV21 only |

## Other tables
limits_by_choice.csv: s_mag, e_s_mag = shift of the distance moduli; theory_error = theory and bolometric error in mag; tip_offset = observed minus predicted (positive: fainter); drop_at_zero = 2 ln L lost if this offset is zero. S_ = brightening by axions after Straniero et al. 2020, G_ = after Gontcharov et al. 2026. _limit = likelihood drop of 2.71, _flat_g and _flat_g2 = Bayesian with a flat prior in g or in g squared, _expected = limit if the tips lay exactly at the prediction, _best = best value. All limits are in units of 1e-13, 95 percent.

plx_dr4.csv: plx, e = parallax and statistical error; n, nb = stars in the cluster region and in the ring; fbg = share of field stars; chi = scatter in units of the listed errors; z = median correction; bf, rb with errors = bright minus faint and red minus blue half; rows = stars downloaded. plx_dr4_program2.csv: also inner_minus_outer = inner minus outer half of the stars by distance from the centre, with its error. plx3, eplx3 in clusters.csv: published DR3 parallax in mas. tips.csv: Tables of Gontcharov et al.; names with _non are for giants that do not vary; s... are errors shared by several clusters, with sign; hot = 1: hot flasher.

## Running the programs
Python 3.10 or later with numpy, scipy, pandas and matplotlib. Every program can be started from any folder with plain `python code/NAME.py`.

| program | what it does |
|---|---|
| check_numbers.py | compares the numbers of the paper with the results |
| scale_shift.py | the distance scale |
| tip_limits.py | the limits (program 2, about two minutes); `toys 350` for artificial data without axions |
| tip_rule.py N | the likelihood of the rule (program 1) with N artificial sets; the log with 1000 sets has five of the seven cases, the log with 0 sets has all |
| omega_cen.py | omega Centauri |
| make_tables.py, figures.py | tables and figures |
| gaia_fetch.py | downloads the stars from the Gaia archive (some hours) |
| cluster_parallax.py dr4, cluster_parallax2.py, clouds.py, quasars.py | parallaxes of the clusters (programs 1 and 2), Magellanic Clouds, quasars; they need the downloads |

tips_lib.py is used by the others. cluster_parallax.py dr3 also needs the package gaiadr3-zeropoint.

Data: ESA Gaia, processed by DPAC. The published tables of Gontcharov et al., Straniero et al., Baumgardt and Vasiliev made this check possible.
The work was done with the help of an AI system, as stated in the paper.
