# Ground velocities follow the predicted motion in 16 of the 23 brown dwarf candidates of Gaia that we can test, and safely contradict one

Arhan Canli, Quantavane, 24 December 2026. Preprint, not peer reviewed. Start with `paper.pdf`.

## In plain words
The Gaia satellite measured how stars swing on the sky. Some swing as if a brown dwarf circled them, a body between a planet and a star. A pair of two similar stars can look the same from space. The speed of the star, measured from the ground, tells them apart.

- **The candidates are Gaia's, not ours**, and C. Vander Galien used the same method first, on 6 December 2026. What we do is test the orbits with independent velocities and count how Gaia's own list fares.
- We tested 265 Gaia orbits with public velocities of the APOGEE survey. For 212 of them Gaia's tables allow a companion below 0.08 solar masses (84 Jupiter masses). We count only these.
- **Gaia's own list of brown dwarf candidates has 2,092 stars, and we can test 23. Sixteen move as a dark companion predicts**, four of them at only two epochs. Only five of the 16 companions are probably below 75 Jupiter masses. Five stars stay open. Two do not fit: one safely, and one probably because the star is active.
- Of 181 orbits on no candidate list, the velocities contradict a dark companion in 71. This is not an error of Gaia: in nearly all of these its tables had left a stellar companion open.
- **Two companions are confirmed at many epochs.** KOI-7151 has one of 25 Jupiter masses (21 to 30). BD+29 2346 has one of 67 (57 to 76); velocities back to 2002 follow it.
- Many of the others rest on two or three separate epochs. That is support, not proof.
- Older velocities from ELODIE, SOPHIE, HARPS and Keck gave good controls, but no further confirmation.

## Files
- `paper.pdf`, `tex/`, `figures/`: the paper and its sources
- `tables/`: all numbers. `COLUMNS.md` explains every column
- `data/`: the APOGEE visits of the 57 stars in Tables 2 and 3 (from VizieR III/286, SDSS DR17)
- `rules/`: the three rules as they were written before the data they name were opened, with their hashes. There is no rule 3. "Referee" in them means a hostile check made within this project. Words such as "NO MOTION" are the names of verdicts.
- `programs/check_numbers.py`: compares the numbers of the text with the tables; needs only Python 3. Run `python3 programs/check_numbers.py`
- `programs/ours/`, `programs/check/`, `programs/second_check/`: the programs of the work and of two hostile checks. A second reader then asked for the changes of this version; the numbers they asked for are in `tables/extra_checks.json`. Paths are shortened, and the large inputs are not included, so they show the method but do not run as they are. The inputs are public: Gaia DR4 (ESA archive), VizieR III/286, J/A+A/616/A7, J/AJ/162/184, and the HARPS and Keck lists named in the paper.
- `logs/`: what the programs printed. The tables of this version come from `uniform_test_and_swap.log` and `uniform_real_pairs.log`. Older logs are kept as they were: `setA_first_test.log` and `setB_first_test.log` hold a twin test that read the wrong column, and "chance of a twin" in the width logs is not to be believed. The paper uses counts of real pairs instead.

## Licence
Text, tables and figures: CC BY 4.0. Programs: the same. Data of Gaia, SDSS, Kepler and the velocity lists keep the terms of their owners.

The work was done with the help of Claude (Anthropic), an AI system, as stated in the paper.
