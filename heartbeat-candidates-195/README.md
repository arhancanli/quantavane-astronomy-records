# 195 heartbeat star candidates from Gaia DR4 orbits and TESS light curves

Preprint: [paper.pdf](paper.pdf), version 1.2, 24 December 2026, not peer reviewed. Author: Arhan Canli (Quantavane, Dubai).

Heartbeat stars are pairs of stars on stretched orbits. At closest approach tides squeeze them, and the light shows a short pulse. Gaia DR4 says when the pulse is due; TESS shows whether it comes. The first paper (doi:10.5281/zenodo.25583146) tested 230 orbits. This one tests the next 8,266.

| stars | what they are |
|---|---|
| 195 | the pulse comes at the predicted time, seen by all programs, in a picture without a model, and at the place of the star |
| 182 | of the 195, in no list of heartbeat stars that we could check |
| 131 | of the 195, the light has the shape and the direction of a tide in both tests |
| 119 | of the 182, the same |

For the other 64 of the 195 the pulse is real, but its nature is open. About 5 per cent of the 195 (3 to 15) may follow the orbit for a reason other than a tide. **They are candidates, not proven heartbeat stars.** All programs and all blind looks were made by one AI system. No person has looked at the light curves yet.

One of the 195, HD 181793, is a published heartbeat star (Uronen et al. 2024). Twelve are candidates of others (R. Flanagan, R. Kadlec), and ten more were measured by Kadlec and not accepted there. The table names the source for each.

## Version 1.2: ground velocities

The surveys APOGEE, LAMOST, GALAH and RAVE have velocities of some of the stars. Compared with the Gaia orbits (nothing fitted again, method after Bashi et al. 2022), the 195 candidates give, in the column `ground_velocities`:

| word | stars | meaning |
|---|---|---|
| `follows` | 14 | two or more nights show the change that the Gaia orbit predicts, and few other clocks fit |
| `leans` | 35 | fits the orbit, but on one night only, or other clocks fit too |
| `says nothing` | 25 | no usable night, two sets of lines that the survey mixes, or no verdict either way |
| `against` | 1 | two or more nights do not fit (TIC 117771474) |
| `none` | 120 | no velocity in these surveys, or no velocity orbit in Gaia DR4 with our period |

One of the 25, TIC 160809775, would be a doubt by the rule; its only spectrum is spoiled and was set aside by hand. The comparison was made for both papers together (256 stars, 85 with a usable night). There the measured changes of velocity are 0.995 +- 0.012 times the predicted ones, and about 4 per cent of the orbits are wrong (2 to 8; less than 11 at 95 per cent confidence). The stars were chosen by a pulse at the Gaia time, so this is not the error rate of Gaia. The rule was fixed after a first, rough comparison had been seen, so the test was not blind. It confirms orbits, not tides.

**Correction:** version 1.1 said that four velocities from the ground do not show the orbit of TIC 39832354. That was too hard, because the zero point of LAMOST had not been taken off. Two usable velocities from the ground fit the orbit, but also many others; two more are flagged as unsure. The orbit is not tested by them. The shape of its pulse stays less certain. By the rule the star stays among the 131 and the 119; without it the numbers would be 130 and 118.

The column `remark` has a sentence for ten stars. No star changed its class. Version 1.1 had compared four stars only; its file `results/ground_velocities.csv` is replaced by the three files named below.

## Files

- `candidates_195.csv`: one line for each candidate.
- `all_399_passing.csv`: the same columns for all 399 stars that pass the rule, with the class and the reason for it.
- `folded_195.csv`: the light curves of the 195, folded on the orbit. 50 steps of phase; phase 0 is the closest approach. `flux_ppm` is the median over all passages after a straight line was taken off each stretch of data (no model used), `scatter_ppm` the scatter from passage to passage, `passages` the number of passages in this step. 17 steps have no data and are empty.
- `check_numbers.py`: counts every number of the paper again from the tables. Run `python check_numbers.py`; it needs no packages. It should end with `wrong: 0` and `not covered: 0`.
- `paper/`: text, figures, tables, and the programs that make them (`python paper/figures.py`, `python paper/tables.py`).
- `results/`: single results. `tested_8393.csv` all stars of the run; `scrambled_700.csv` light curves with the orbit of another star; `second_program_459.csv` and `third_program_1197.csv` the two other programs, true and false orbits; `looks.csv` all marks of the three looks; `positions.csv` place of the pulse in single sectors; `other_causes_399.csv` strength of other explanations; `multiples.csv` signals at multiples of the orbital frequency; `false_passes_29.csv` and `wrong_direction.json` for section 4 of the paper; `orbit_list_counts.json`; `first_paper_96.csv` stars of the first paper; `ground_stars_256.csv` the comparison with ground velocities, one line per star for both papers, because the numbers for the whole class rest on both; `ground_nights.csv` every night, used or not, with the reason; `ground_orbits.csv` the Gaia orbits used.
- `rule/`: the rules with their checksums and amendments, unchanged. `RULE.md` and its two amendments belong to the search (the amendments were written after results had been seen). `REF_RULE.md` belongs to the third program; in it "lane" means the first two programs and "referee" the later check. `STRENGTH_RULE.md` belongs to the column `strength`, `GROUND_RULE.md` to the ground velocities. The rules also name tests that are not part of the paper: whether the orbits turn (not measured) and how many pairs show a pulse (no number is given, because the rule misses too many pulses).
- `looks/`: pictures, marks and keys of the blind looks. Look 1 failed (28 of 60 scrambled curves called clear); one page is kept as an example.
- `programs/`: the programs as they were run, with paths shortened. They read light curves that they fetch from the public archives, so they show how the work was done and are not a finished package. `first/` search, positions and first two looks; `second/` the second program; `third/` the third program, third look and final classes; `lists/` comparison with the lists of others; `ground/` ground velocities; `tables/` the program that made the tables.

## Classes

A: candidate. B: clear, but eclipses rule the light curve. C: doubtful. none: rejected.

## Columns of the two star tables

| column | meaning |
|---|---|
| `gaia_dr4`, `tic`, `name` | Gaia DR4 number, TESS number, name in SIMBAD (empty if none) |
| `ra_deg`, `dec_deg`, `G` | position (degrees, Gaia DR4), magnitude |
| `class` | see above |
| `status` | `new`: in no list of heartbeat or variable stars we could check; `known variable`: listed as variable or eclipsing, but not as a heartbeat star; `candidate of others`; `published heartbeat star` |
| `strength` | `plain` if `strength_z` is 5 or more, else `weak`; says how easily the pulse is seen, nothing more |
| `tide_shown_by_both` | `yes` if both tests prefer a tide to light and heat of the companion and the angle can be measured |
| `marks` | h1, h2: light and heat of the companion fit about as well in the first (h1) or third (h2) program; d: the angle says little (`sin2i_light` below 0.25); m: on the star only after the motion of the image was fitted; w: the third look was not sure; s: plain waves fit somewhat better; g: flagged as variable by Gaia DR4 without a type; p: possible pulsation. Given for class A only |
| `ground_velocities` | do velocities from the ground follow the Gaia orbit: `follows`, `leans`, `says nothing`, `against`, `none` (see above); `not compared` for stars that are not candidates |
| `remark` | a sentence on single stars, mostly on their ground velocities |
| `heartbeat_source` | who named the star as a heartbeat star or candidate before |
| `known_as` | type and source where the star is listed as variable or eclipsing |
| `vsx_entry_is_fainter_neighbour` | 1 if the VSX entry is more than 3 magnitudes fainter, so it probably belongs to another star nearby |
| `kadlec_2026` | what the table of Kadlec (doi:10.5281/zenodo.24698348) says about the star |
| `period_d`, `t_closest_btjd` | period (days) and time of closest approach (BJD - 2457000), fitted to the light near the Gaia orbit; no errors |
| `period_gaia_d`, `period_gaia_err_d`, `ecc`, `ecc_err`, `omega_gaia_deg`, `K_kms`, `orbit_type` | orbit of Gaia DR4: period and error, eccentricity and error, argument of periastron, velocity amplitude, type of solution |
| `omega_light_minus_gaia_deg` | angle from the light minus angle from Gaia (first program) |
| `gaia_dr3_orbit` | type and period of the orbit in Gaia DR3, or `none` |
| `teff_K`, `R1_rsun`, `M1_msun` | temperature, radius, mass from Gaia photometry, treating the pair as one star; rough |
| `pulse_peak_to_peak_ppm`, `pulse_expected_ppm` | full height of the pulse in parts per million, and the simple estimate of the tide at closest approach |
| `sin2i_light` | sin^2 of the inclination that the tidal model asks for |
| `strength_z`, `passages` | strength against wrong periods, number of passages covered (first program) |
| `second_program`, `third_program`, `third_program_D` | verdicts; strength in the third program |
| `blind_look_1`, `_2`, `_3` | y clear, e clear with eclipses, m not sure, n nothing; empty: not in this look |
| `position`, `position_only_after_motion_correction` | place of the pulse in the TESS pixels |
| `eclipse_depth_ppm`, `ruled_by_eclipses` | depth of the deepest eclipse found (empty: none), and whether eclipses rule the light curve |
| `tide_minus_heat` | tide against light and heat in the third program; above 9 the tide is preferred |
| `heat_fits_as_well_first_program` | the same question in the first program |
| `pulsation_multiple` | multiple of the orbital frequency at which the first and the third program both see a signal |
| `gaia_variable_without_type` | flag in Gaia DR4 |
| `class_before_the_check`, `reasons` | class before the later check, and why it changed (`pending`: the second program or the position was still missing) |

## Data and licence

Gaia DR4 (ESA/Gaia/DPAC), TESS (NASA, MAST archive), APOGEE (SDSS, Data Release 17), LAMOST (Data Release 11), GALAH (Data Release 4) and RAVE (Data Release 6) are public. Table, figures and text: CC BY 4.0. Programs: MIT.
The work was done with the help of Claude (Anthropic), an AI system, under the author's direction; see the acknowledgements in the paper.
