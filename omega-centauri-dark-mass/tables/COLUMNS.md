# Columns
"Cost" is always 2 x (ln L of the best model minus ln L of this model). Half-mass radius: the radius that holds half of the dark mass, in parsec. 1 parsec = 206,265 times the distance from the Earth to the Sun.

**stars.csv** (from Haeberle et al. 2024b and 2025, our selection): number in oMEGACat II; letter in print; position east and north of the centre of Anderson and van der Marel 2010 (201.696833, -47.479569), arcsec, epoch 2012; motions and errors, milliarcseconds per year; magnitudes; speed on the sky at 5.43 kiloparsec, km/s.
**speeds.csv**: speed along the line of sight as printed, its error, the same minus the speed of the cluster (232.99 for JWST, 232.78 for MUSE), source, and whether the main fit uses it.
**versions.csv**: one row per fit. mass_lo, mass_hi: nominal 99 per cent (cost below 6.63), suns; mass_best: best point of the grid; rh99, rh999: largest half-mass radius with cost below 5.41 and 9.55; cost_rh01: cost of the best swarm with 0.1 parsec or more; inside003: least mass within 0.03 parsec, suns; life_20, life_5, life_1.4, life_0.6: longest life within the limits for members of 20, 5, 1.4 and 0.6 suns, million years; cost_20_100 and the like: cost of the best swarm with members of 20 suns that can live 100 million years (nan: none in the grid). shape: core = Plummer, cusp = Jaffe.
**cost_grid.csv**: cost for every mass and size of every fit (empty: not computed because already far off).
**life_cost.csv**: cost of the best swarm that can live at least so long.
**false_centres.csv**: gain from a compact dark body (scale up to 0.1 parsec) over no or a wide one, and gain from any dark body, at 41 false centres and the true one; motions on the sky only.
**artificial_clusters.csv**: what was put in and what came back. cost_of_a_ge_0.1pc: cost of a swarm with a Plummer scale of 0.1 parsec or more (half-mass radius 0.13).
**leave_one_out.csv**: second version of program 1, one star left out at a time, fitted at five half-mass radii: cost at each, the smallest cost for 0.13 parsec or more, and the 99 per cent limit read between two sizes.
**ring_counts.csv**: stars of our selection by distance from the centre and speed on the sky (km/s).
