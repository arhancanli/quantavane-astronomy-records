# The spur of the GD-1 stream moves with the stream: a test of the single flyby

Arhan Canli, Quantavane, 24 December 2026. Preprint, not peer reviewed. Start with `paper.pdf`.

## In plain words
GD-1 is a thin stream of old stars about 25,000 light-years away, probably a star cluster pulled apart by the Milky Way. It has a gap, and beside the gap a side branch of stars, the spur. In 2019 and 2020 Ana Bonaca and colleagues explained both by one compact object that flew past the stream, and printed how the stars of the spur should move today if that is what happened. They asked for this to be tested. Gaia Data Release 4 (December 2026) makes it possible.

- The spur moves with the stream. The difference is -0.035 +- 0.016 thousandths of an arcsecond per year along the stream and +0.001 +- 0.009 across it, with 0.015 more for systematic errors. That is about 1 km/s or less.
- The main published model wanted +0.46 along the stream at the middle of the spur.
- In such models the offset is almost entirely an effect of distance: they put the spur behind the stream, mostly by 150 parsecs or more. Read in this way, the measured motion puts it at the distance of the stream itself.
- We simulated flybys that make the gap and the spur. At most a few in a hundred agree with the measured motion: 1.4 per cent with the Galaxy model of 2019 (0.8 to 2.5 in four runs), 3.6 (1.7 to 6.5) for the flybys inside the ranges printed in 2019 that leave the radial velocity unchanged, below 0.1 per cent with a modern Galaxy, about 1 per cent in a separate check. The runs did not converge well, so only the order of magnitude counts. Flybys less than 0.25 billion years ago by objects of about 10^8 suns make up a third of our family in the Galaxy of 2019 and nearly all of it in the modern one. Most of these lie outside what was proposed in 2019, and they put the spur up to 1000 parsecs behind; without them it is 160 to 360 parsecs, as in the separate check.
- So the result speaks against a single flyby as it was worked out, but does not exclude it. It says nothing about dark matter as such. Other causes (the Sagittarius dwarf galaxy, a parent dwarf galaxy, the bar of the Milky Way, the Large Magellanic Cloud, the cluster itself) were not tested.
- That the spur moves nearly like the stream was already printed from older data. New are the comparison with the flyby models and the distance.
- This was not a blind test, and our first version claimed too much. The paper says what was changed.

## Files
- `paper.pdf`, `tex/`, `figures/`: the paper and its sources
- `tables/`: `motion.csv` (Table 1, both programs), `spur_box_all_stars.csv` (all 989 stars in the spur box, no cut on motion; `probability` is the chance of sharing the common motion), `off_stream_stars.csv` (motions of unrelated stars), `stars_moving_with_stream.csv`, `stream_track.csv`, `printed_curves_2019_fig4.csv` (read from the vector drawing of Figure 4 of Bonaca et al. 2019), `flyby_runs.csv` (the eight runs), `flyby_parts.csv` (recent and older flybys, and those inside the ranges printed in 2019), `flybys.csv` (4,000 draws from each run with their predictions), `flyby_summary.json`; `COLUMNS.md` explains every column
- `rules/`: both rules, written before the respective run, with their hashes
- `programs/check_numbers.py`, `programs/figures.py`
- `programs/second_run/`: the programs, inputs and logs behind the paper. `m2.py` measures the motion, `dl_sim.c` and `fam2.py` simulate the flybys, `orbit2.py` fits the orbit in a modern Galaxy, `fam2_read.py` compares, `pull2.py` asks the Gaia archive
- `programs/first_run/`: the first version, as it was. Its claim of 9.6, 7.6 and 9.6 sigma is withdrawn (paper, section 8)
- `check/`: the separate check, with its own programs, star list and logs. "Lane" in it means the programs of the first version

## Run it
Checking the numbers of the paper needs only Python 3.8 or later, from this folder:

    python programs/check_numbers.py

The figures (numpy, matplotlib), from the tables:

    python programs/figures.py

The measurement (numpy, scipy, astropy; seconds):

    python programs/second_run/code/m2.py controls ; python programs/second_run/code/m2.py open

The flybys (about an hour on one core):

    cd programs/second_run ; cc -O3 -ffast-math -shared -fPIC -o code/dl_sim.dylib code/dl_sim.c -lm ; sh code/run_all_flybys.sh ; python code/fam2_read.py

## Sources of the data
Gaia Data Release 4 (ESA/Gaia/DPAC). Star table: A. M. Price-Whelan and K. Tavangar, doi:10.5281/zenodo.15428120 (CC BY 4.0), from Gaia DR3 and Pan-STARRS1. Distances and velocities for the orbit: E. Jarvis et al., doi:10.5281/zenodo.23599156 (CC BY 4.0), from DESI. Members along the whole stream: C. G. Palau, doi:10.5281/zenodo.24887521 (CC BY 4.0). Orbit of 2019 and three small files: https://github.com/abonaca/gd1_spur and https://github.com/abonaca/spur_rv (MIT licence).

## Licence
CC BY 4.0. The files of the sources above belong to their owners and are included for checking. The work was done with the help of an AI system, as stated in the paper.
