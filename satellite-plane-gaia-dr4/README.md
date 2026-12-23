# Faint satellites of the Milky Way and the plane of the classical ones, with Gaia DR4 motions

Author: Arhan Canli, Quantavane, Dubai (arhan@quantavane.com). 24 December 2026. Preprint, not peer reviewed. Licence: CC BY 4.0.

**The question.** About half of the ten bright "classical" satellites of the Milky Way orbit near one plane and in the same sense. Which share of the faint satellites does the same, once those that arrived together with the Large Magellanic Cloud are set aside?

**The answer.** 8.3 of 35 faint satellites have their orbital pole within 37 degrees of the normal of the plane; chance gives 4.9 (p of 0.03 to 0.04 with simulated errors). The share that belongs to a plane is about 0.15 and below 0.38 (95 percent) if that plane is as thin as the classical one. The count depends on which satellites are assigned to the Cloud; the limit does so much less. Simulations with dark matter give a share near 0.31, inside the limit. So the faint satellites speak against neither side of the debate.

**What is not new.** The classical satellites (5.6 of 10 against 1.7) are a known pattern in the same ten galaxies. Bayraktar (10.5281/zenodo.25577195) was the first to compare their DR4 poles with simulations. The DR4 motions of the faint satellites were measured by del Pino et al. (arXiv:2612.13680), not by us.

**A mistake to know about.** Our first run lost four galaxies through a fault in a program and gave a wrong answer for one of the tests. Section 10 of the paper tells how.

## Files
| file | content |
|---|---|
| paper.pdf | the paper |
| paper/ | its LaTeX text, used by the number check |
| data/table_satellites.csv | 55 satellites: motions of DR3 and DR4, poles, errors, membership in each list of the Cloud's family |
| data/own_motions.csv | our own DR3 and DR4 motions from the Gaia archive, with the marks for acceptance |
| data/membership.csv | all 86 objects we looked at, with the reason why each is in or out |
| rule/RULE_sealed.md | the rule, written before any DR4 motion of a faint satellite was seen; RULE_sealed.sha256 is its checksum |
| rule/ADDITIONS.md | everything that was added or repaired later, with dates |
| code/ | all programs |
| logs/ | their output |
| figures/ | the figures |

## Columns of data/table_satellites.csv
| column | meaning |
|---|---|
| galaxy, name | short key and name in the Local Volume Database |
| group | classical, faint, or cloud (family of the Large Magellanic Cloud in the sealed rule) |
| ra, dec | place in the sky, degrees, ICRS |
| distance_kpc, e_distance | distance from the Sun and its error, kpc |
| distance_centre_kpc | distance from the centre of the Galaxy, kpc |
| vlos, e_vlos | velocity along the line of sight from the Sun and its error, km/s |
| vlos_assumed | 1: no measured velocity; zero in the frame of the Galaxy with an error of 120 km/s is used |
| pmra_dr3, pmdec_dr3 with e_ and corr_dr3 | published DR3 motion (pmra includes cos dec), errors and correlation, mas/yr. In the tests 0.023 mas/yr is added to the errors in quadrature |
| source_dr3 | its source, as named in the Local Volume Database |
| pmra_dr4, pmdec_dr4 with e_ and corr_dr4 | DR4 motion, total errors and correlation, mas/yr |
| member_stars | member stars used for it (del Pino et al., P of at least 0.9) |
| source_dr4 | its source |
| l_pole, b_pole | direction of the orbital pole, Galactic degrees |
| spread_pole | spread of the pole due to the errors, degrees |
| angle_to_normal | angle between the mean pole and the normal (169.3, -2.8), degrees |
| in_plane, in_opposite | part of the pole within 36.87 degrees of the normal, and of the opposite point |
| by_chance | the same part for random directions of motion at this place |
| main_sample | 1: in the count of the paper (10 classical, 35 faint) |
| in_rule | 1: in the sample of the sealed rule that has a DR4 motion |
| new_after_rule | 1: announced after the rule was written |
| cloud_kallivayalil18_patel20 | 1: long-term companion of the Cloud (Kallivayalil 2018, Patel 2020) |
| cloud_rule_erkal20 | 1: in the list of the rule (Erkal and Belokurov 2020, Patel 2020 all) |
| cloud_vasiliev24_present | 1: present member (Vasiliev 2024); this list defines the main sample |
| cloud_battaglia22 | 1: likely, possible or captured (Battaglia 2022) |
| cloud_vasiliev24_past | 1: present or past member with a probability above 0.2 (Vasiliev 2024) |
| prob_cloud_vasiliev24, prob_cloud_own_orbits | probabilities; empty: not listed |

data/own_motions.csv: motions and errors in mas/yr as above; stars_above_half (stars with a membership above 0.5), gain_2lnL (against no satellite), second_best_worse_by (difference in ln L to the second solution), accepted (1: gain above 25, at least 4 stars, second solution worse by more than 4), and the uncorrected DR4 values of del Pino et al. for comparison. The frame correction and the systematic error are not included.

data/membership.csv: key, name, group, kpc (from the centre), dr3 (source of the DR3 motion), dr4 (yes/no), rule (in, "in, DR3 step only", out), main (in the main sample), reason.

## Running the programs
Python 3.10 or later with numpy, scipy, astropy and matplotlib. Every program can be started from any folder with plain `python code/NAME.py`; all inputs are in data/.

| program | what it does |
|---|---|
| satplane_sample.py | the sample, with counts at every step |
| satplane_table.py | table of poles (program 1) |
| satplane_eval.py P 500 | program 1: counts, share, step from DR3 to DR4. For the main sample: P 200 drop=delve_2 tag=P35 |
| satplane_second.py P 2000 loo=1 tag=P_rule | program 2: the same with other methods. Options: drop=, normal=, sig=, sys3=, next= |
| satplane_lists.py | program 2: all lists of the Cloud's family |
| satplane_limit.py drop=delve_2, satplane_k3.py drop=delve_2 | limits; artificial planes put into the data |
| satplane_second.py O 2000 loo=1 tag=O, satplane_eval.py O 400 tag=O | both programs on our own motions |
| satplane_steps.py | program 2: the step galaxy by galaxy |
| satplane_orbit.py | orbits over one billion years |
| third_count.py, third_orbit.py data 600, third_orbit.py random 600, third_lists.py, third_like.py, third_extra.py, third_search.py, third_new.py, third_step.py 1000 | program 3, written for a hostile check |
| own_fields.py, own_motions.py, own_accept.py | our own motions from the Gaia archive (needs the network, about an hour) |
| satplane_figures.py, make_tables.py | figures and tables of the paper |
| check_numbers.py | compares the numbers of the text with the results |

satplane_lib.py, satplane_model.py, third_core.py and third_key.py are used by the others. The other files in data/ are inputs and results that the programs exchange; gaia_columns.csv is ESA's description of the Gaia columns used for our own motions.

## Sources
Places, distances, velocities and DR3 motions: Local Volume Database, release 1.1.3 (Pace 2025, github.com/apace7/local_volume_database), and the papers named there; data/lvdb_used.csv and data/lvdb_pm_used.csv are the rows we used. DR4 motions: del Pino et al. 2026 (arXiv:2612.13680, Table A.1), Gaia Collaboration 2026 (arXiv:2612.04025) for the Large Magellanic Cloud, Chandra et al. 2026 (arXiv:2612.35461) and Wechsler et al. 2026 (arXiv:2612.15439) for the three new galaxies. Please cite these authors if you use the values.

The work was done with the help of Claude (Anthropic), an AI system, as stated in the paper.
