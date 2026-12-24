# The dark mass in the heart of omega Centauri: one body, or a swarm of dead stars that could not last

Arhan Canli, Quantavane, 24 December 2026. Preprint, not peer reviewed. Start with `paper.pdf`.

## In plain words
Omega Centauri is the most massive star cluster of the Milky Way. In 2024 M. Haeberle and colleagues found stars at its centre that move too fast for the cluster to hold, and argued first that one black hole holds them. On 10 December 2026 K. Goold and colleagues published the speeds of these stars along the line of sight, measured with the Webb telescope, and a lower limit of 16,600 suns. Others think that the dark mass is a swarm of small dead stars.

- We fitted all 2,292 well-measured stars near the centre together with the new speeds. The dark mass is 20,000 to 45,000 suns. At least 16,000 suns of it lie within 0.03 parsec, about 6,000 times the distance from the Earth to the Sun.
- A swarm small enough to fit would fall apart: black holes of 20 suns within 4 to 9 million years, neutron stars within 40 to 95 million, white dwarfs within 86 to 204 million. The cluster is about 12,000 million years old. So a swarm is **strongly disfavoured**, and the mass is most simply one black hole.
- This is **not a sight of the black hole**. No star has been seen to curve yet. We predict how much star A should curve (0.018 milliarcseconds per year squared, 0.009 to 0.037). Webb may show it by 2028.
- The limit on the size leans on two stars, A and C. If star A misleads us, as little as 12,500 suns may lie within 0.03 parsec, and a swarm could last 40 per cent longer. That is still far too short.
- The ranges called "99 per cent" are nominal. On artificial swarms made by us the size limit held in 10 of 12 (small) and 7 of 12 (wide) cases, the mass range in 12 and 7 of 12. For swarms with a steep cusp, fitted with the wrong shape, both held in only 2 of 12.
- T. Swanson put mass and size on one map before us (Zenodo, 18 December 2026), with five stars and pulsars, without the new speeds. That fit already prefers a compact body.
- The team that proposed a wide swarm in 2025 answered the fast stars with a higher escape speed of the cluster. With the new speeds, 10 per cent more is not enough. A halo of dark matter has not been tested here.

The paper says what an opponent can still hold and what went wrong on the way.

## Files
- `paper.pdf`, `tex/`, `figures/`: the paper and its sources
- `tables/`: all numbers; `COLUMNS.md` explains every column
- `rules/`: the rule as fixed before the catalogue was opened, with three dated amendments and the hashes of every state. The sizes `a` in it are scales of Plummer's law; the radius that holds half of the mass is 1.305 times larger.
- `programs/check_numbers.py`: compares the numbers of the text with the tables and logs; needs only Python 3
- `programs/make_tables.py`, `tex_tables.py`, `figures.py`: tables from `results/`, tables of the paper, figures
- `programs/program1/`: the first program. Order: `midbh_extract.py`, `midbh_ring.py`, `midbh_fetch.py` (load the catalogue), `midbh_fit.py stage1`, `midbh_stage2.py`; `midbh_second.py` is its second version, `midbh_loo.py` leaves out one star at a time, `midbh_bend.py` gives the bend of stars A and C.
- `programs/program2/`: the critical check, written later without code in common. "Referee" in it means this check, made within the project, and "lane" the work with program 1. Start with `midbh_c2_run.py` and `midbh_c2_mock.py`.
- `programs/check3/`: a third, small check of the lifetimes, the refill, the escape speed and the bend of star A, by a second reader within the project; its output is `logs/check3_*.log`
- `results/`: output of both programs, from which the tables are made
- `logs/`: what the programs printed. In `program1_speeds.log` 2e+30 means "not computed, already far off in the first stage". Lifetimes in `program1_both_nets.log` use an older formula and are about a quarter too long; the paper and `tables/` replace them. `program2_simple.log` holds the argument without a detailed model.

The programs are as they were run; only paths were shortened to `WORK/`.

## Data
Motions: Haeberle et al., doi:10.5281/zenodo.14978551 and doi:10.5281/zenodo.11104046 (CC BY 4.0). Speeds: Goold et al. 2026 (arXiv:2612.17784, table 1) and Nitschai et al. 2023. `tables/stars.csv` is a part of the first catalogue and must be cited as theirs.

Licence: CC BY 4.0. The work was done with the help of an AI system, as stated in the paper.
