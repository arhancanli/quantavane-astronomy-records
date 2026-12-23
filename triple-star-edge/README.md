# Where triple stars stop: tables and programs

These files belong to the paper `paper.pdf`: "Where triple stars stop: the edge of stability in Gaia DR4, and a triple beyond it whose outer orbit runs backwards" (A. Canli, 23 December 2026, preprint, not peer reviewed).

## In short

A triple star is a close pair with a third star further out. If the third star comes too close, the system falls apart. Gaia DR4 has measured both orbits for about a thousand triples. We looked where the real ones stop.

- The ratio of the two periods stops at an edge. It lies at 0.94 +- 0.06 of the limit that Mardling and Aarseth gave in 2001.
- Below 0.89 of that limit there are 7 systems. Random pairs of the same orbits give about 70. Two of the 7 have a false inner orbit.
- A test with invented triples shows that a search like Gaia's would have found most of the missing ones.
- In our calculations of flat triples half break up within 10,000 outer orbits at 0.89 of the limit, close to the edge.
- One star beyond the edge, Gaia DR4 5631957531114701056, has an outer orbit that runs against the inner one. W. Fung listed it as retrograde on 22 December 2026, before us. Its inner orbit is clear in the positions but only at 2 sigma in the velocities. The table of predicted velocities for spring 2027 can confirm or refute it.

## What is not settled

- The 0.94 +- 0.06 is the spread of several variants of the analysis. The measurement was not blind.
- The test with invented triples uses fixed ellipses, the scan pattern of three stars and our own copy of the search.
- Whether the edge follows the outer eccentricity exactly as in the formula of 2001, and why it seems to lie further out for inner periods below 30 days, is open.

## Tables (`tables/`, columns explained in `COLUMNS.csv`)

| file | content |
|---|---|
| `near_edge.csv` | all 57 systems beyond the edge or within 20 per cent of it |
| `edge_sample.csv` | the 580 triples used for the edge |
| `impossible_solutions.csv` | 88 published pairs of orbits that no three stars can follow |
| `predicted_velocities.csv` | expected velocities of the backward star, February to June 2027 |
| `integrations_flat.csv` | the 373 calculated flat triples |

## Programs (`programs/`)

- `first/`: the first program (samples, edge, Bulirsch-Stoer integrator).
- `second/`: the second program, written separately (samples, edge, invented triples, refit of the raw positions, velocities, Taylor integrator).
- `paper/`: makes the tables, figures and numbers of the paper. `run_all.sh` repeats this from the files in `data/`; `check_numbers.py` compares the paper with the files.

Python 3 with numpy, scipy and matplotlib; a C compiler for the two integrators.

## Data (`data/`)

Extracts of the Gaia DR4 tables (`mo*.csv` from `nss_multiple_orbits` and its supplement, `ms*.csv` from `nss_masses` and its supplement, `val.csv` from `nss_orbital_alternative_validation_criteria_k2_a0`, `gs.csv` from `gaia_source`), epoch velocities of 181 stars (`rv.json`: time in days since 2010.0, velocity, error), raw positions of seven stars (`ep/`), input and output of the three-body runs, and the results in between (`results/`). The Multiple Star Catalogue and the list of Borkovits et al. (2016) are not copied here; to repeat that comparison put them into `data/msc/` and `data/bork/`.

This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium).

The work was done with the help of an AI system, as stated in the paper. Licence: CC BY 4.0.

Note: runs that break up are chaotic. On another computer or with another compiler the life of such a run can come out differently; whether it survives does not change in our tests.
