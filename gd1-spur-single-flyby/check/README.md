# The separate check
Written after the first version of this work and before the second, by a second hand within this project (not by an outside specialist). It shares the public star table and the Gaia archive with the main programs, not their code.

- `r_common.py`, `r5_data.py`, `r5b.py`, `r5c.py`: motion of the spur, output in `offset.log`; star list `spur_clean.txt`, archive rows `dr4_box.csv`
- `r_sim.c`, `r_mod.py`, `r_like.py`, `r4_chain.py`, `r9_family.py`: flybys sampled with the score of Bonaca et al. 2019, output in `family.log` (the chains themselves are too large and are not included)
- `r7_orbit.py`: orbit in a modern Galaxy; `r13_dist.py`, `distance.log`: the motion as a distance; `r10_dist.py`, `r10_dist.log`: distance from Pan-STARRS colours; `r16_geom.py`, `r16_geom.log`: place in space; `r8_rv.py`: DESI velocities
- `r3_modelA.py` also calls the compiled C routine of github.com/abonaca/gd1_spur, which is not included
- Repair of 24 December: in `r_like.py`, line 3, a comment had swallowed the rest of the line, so the programs that use it stopped with an error. The line break is put back; with it the stored values of the chains come out exactly
- Its share for the modern Galaxy (up to 6 per cent) rests on two flybys, one of them (closest distance 0.7 pc) too close for the time step used, and is not used in the paper
- `pub/`: three small files of github.com/abonaca/spur_rv (MIT licence)

"Lane" in these files means the programs of the first version. They were run in a folder next to it, so paths to its data (`L+'/data/...'`) have to be set to `programs/second_run/data`.
