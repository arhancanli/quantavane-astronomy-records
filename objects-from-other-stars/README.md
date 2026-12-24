# Nine years without another inert object from another star: a limit on the sizes, and on how many Rubin will find

Arhan Canli, Quantavane, 24 December 2026. Preprint, not peer reviewed. Start with `paper.pdf`.

## In plain words
Three objects from other stars have been seen passing through the Solar System. The first, 1I/'Oumuamua in 2017, was a small body without a coma. The other two were active comets. No second body without a coma has come in more than nine years. We ask what that says.

- If about one inert body per ten cubic au is of 1I's size or larger (0.1 per cubic au, the usual number), and sizes follow one simple law, then the law also says how many large bodies there are. Large bodies can be seen from far away. The asteroid surveys should have found some.
- For a law with slope 3 they should have found about 7 since 2017. They found none. The chance of that is about 1 in 100.
- Slopes flatter than about 3.4 are excluded. If we change one choice at a time, this limit moves between 3.0 and 3.8. If two unfavourable changes come together, it can fall to 2.9. So 2.8 and flatter is excluded in every version, 3 in all eight versions with one change at a time, and 3.5 and 4 are not excluded.
- A separate check, from the dates on which 3,077 asteroids were last seen, gives nearly the same: 6.4 or 5.1 expected finds at slope 3, depending on how it is tied to new asteroids, against 6.7.
- This holds only if the law means inert bodies of every size. If the two comets are counted too, only slopes flatter than 2.6 to 2.95 are excluded. If every body larger than about 0.8 km is active, nothing is excluded.
- One forecast for the Rubin Observatory uses such laws and expects 6 to 51 finds in ten years. Our limit leaves at most about 10 inert ones (6.5 to 17 with one change, up to 23 with two). Without any size law the limit is 14.
- The test was not blind. We knew that nothing had been found. Our first version claimed too much and was corrected after two critical checks made within this project; the paper says how the numbers moved.

## Files
- `paper.pdf`, `tex/`, `figures/`: the paper and its sources
- `tables/`: `main.csv` (main result), `versions.csv` (all versions), `reach.csv` (volume searched by size), `reach_by_size_other_routes.csv`, `rubin_without_size_law.csv`, `asteroids.csv` (the control), `surveys_2023.csv` (ATLAS and Catalina alone), `facts.json`; `COLUMNS.md` explains every column
- `rules/`: both rules with their amendments and the hash of each stage. "Referee" in them means the critical check with the second program, "lane" the first program.
- `programs/`: `check_numbers.py`, `make_tables.py`, `figures.py`
- `first_and_second_program/`: the first program (`code/`, `results/`, `logs/`) and the second (`check2/`), as they were, with their output. The second still contains the mistake described in section 4 of the paper.
- `separate_check/`: written separately for the second critical check. `c4_recur.py` and `c4_reach.py`: reach from the dates on which numbered asteroids were last seen; `c4_three.py`: the paths of 1I, 2I and 3I; `c4_123.py`: the multiplier; `c4_iso.py`: the simulated objects tested without orbits; `c4_engel.py`: the surveys of 2005 to 2012; `c4_laws.py`, `c4_versions.py`, `c4_final.py`, `c4_table.py`: size laws and versions. Only the paths were changed. "Lane" in them means the third program.
- `third_program/`: the one used for the paper. `iso_cover_get.py` asks for the exposures, `iso_point_sim.py` simulates asteroids and objects from other stars, `iso_point_fit.py` measures the reach, `iso_final.py` gives the main table, `iso_after.py` the versions computed afterwards, `iso_three_total.py` what 1I, 2I and 3I could have collected over their whole passage. `data/cover/` holds the 221,853 exposures of 2023 at 412 places (telescope number, modified Julian date, limiting magnitude, filter; telescopes in the order of the list at the top of `iso_cover_get.py`).

## Run it
Checking the paper needs only Python 3.8 or later. The check also computes the main table again from `tables/reach.csv` alone:

    python programs/check_numbers.py

The rest needs numpy, scipy and matplotlib and less than 1 GB of memory. Tables and figures, from this folder:

    python programs/make_tables.py ; python programs/figures.py

The main table from the measured reach, in `third_program/`:

    python code/iso_final.py . ; python code/iso_after.py . ../first_and_second_program/check2

The last-seen dates and the three real objects, from this folder (seconds):

    python separate_check/code/c4_recur.py . ; python separate_check/code/c4_three.py . ; python third_program/code/iso_three_total.py .

Everything from the start (about 30 minutes). The simulated objects are not included because of their size; they come out the same because the random numbers are fixed. In `first_and_second_program/check2/`:

    python code/ref_neo.py .
    python code/ref_sim.py . neo 17,19,3000,0 17,19,3000,1 19,20,6000,0 19,20,6000,1 20,21,8000,0 20,21,8000,1 21,22,10000,0 21,22,10000,1 22,23,20000,0 23,24,30000,0 24,25,50000,0 25,26,70000,0 26,27,90000,0 27,28,100000,0

then in `third_program/`:

    python code/iso_point_sim.py ../first_and_second_program/check2 .
    python code/iso_point_fit.py ../first_and_second_program/check2 . > log/fit_full.log

then from this folder: `python separate_check/code/c4_lane_dump.py .`, `c4_reach.py`, `c4_123.py`, `c4_iso.py`, `c4_engel.py`, `c4_versions.py . 1.575`, `c4_final.py`.

Please do not download the exposures again without need. If you do, `iso_cover_get.py` sends one request at a time, 412 in all, about 50 minutes. The first program also needs files that are not included: Rubin's public visit tables (addresses in `iso_visits_get.sh`, `iso_big_get.sh`) and a published model population of near-Earth asteroids.

## Sources of the data
Exposures: CATCH, Small-Bodies Node of NASA's Planetary Data System, University of Maryland (https://catch.astro.umd.edu), asked on 24 December 2026; data of the ATLAS project and the Catalina Sky Survey (doi:10.26033/80fq-dn90). Orbits: Small-Body Database, JPL. Finds per year and survey: Center for Near Earth Object Studies, JPL (table of 23 December 2026).

## Licence
CC BY 4.0. The files of the sources above belong to their owners and are included for checking. The work was done with the help of an AI system, as stated in the paper.
