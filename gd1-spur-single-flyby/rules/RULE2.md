# RULE2, darklump (spur of GD-1). Written 24 Dec 2026 11:28 +04
NOT blind. Seen before this rule: our own first result (RULE.md, data/open.log) and all numbers of the critical check (check2/STATE.md): offset along the stream -0.028 +- 0.014, across +0.005 +- 0.007 mas/yr, 60 stars; 0.18 mas/yr per 100 pc; spur minus stream -15 +- 17 pc; flybys 150 to 320 pc behind; about one flyby in a hundred agrees. This rule fixes what will be quoted from our OWN second run, whatever comes out.
## 1. Motion
Stars: colour of GD-1 (CMD_cut of the public table of Tavangar & Price-Whelan 2025, Pan-STARRS), height above the stream 0.62 to 1.85 deg, -36 < phi1 < -26.5, Gaia DR4: RUWE < 1.4, parallax within 3 errors (+0.05) of 0.125 mas, mean motion error < 0.25 mas/yr. NO cut on motion (the source table itself was cut at about +-2 mas/yr around the whole stream). Stream motion at the same phi1: 5th order polynomials through stars within 0.35 deg of the stream.
Quoted: maximum likelihood over the WHOLE motion plane (one common motion with free own scatter plus a background smoothed from stars 1.9 to 4.2 deg off the stream; six starting points, among them the printed places), errors from the likelihood, plus 0.015 mas/yr per axis for systematics. Also quoted: three pieces along the spur, bright and faint half, and the reference without any polynomial. No number of sigmas against a model goes into the title or abstract.
Printed curves of Bonaca et al. 2019 (Fig. 4): model A (their fiducial model) is the main one, B and C are examples. Each is used only between the edge of the gap and the end of its own spur. Size 0 = no offset, 1 = as printed.
## 2. Distance
Our own flybys (part 3) give the straight line between offset along the stream and distance of the spur behind the stream (at phi1 = -34.5, -31.5, -28.5, weighted by the picture). Measured offset divided by its slope, after its zero point = distance of the spur behind the stream. Quoted for both Galaxies; error from the motion, the scatter of the line, and the difference between the two. It assumes that spur and stream share their velocity in space as in flyby models; said wherever the number is used.
## 3. Family of single flybys
Program code/dl_sim.c + fam2.py: line of stars on the orbit, Hernquist sphere, time 0.1 to 1.5 Gyr, closest distance up to 200 pc per axis, speed up to 600 km/s per axis, log mass 5.5 to 9, log radius 0 to 3 pc, place +-4 Myr: all flat. Picture score: the one of the first version (gap at -40, height of the spur 0.5, 0.75, 1.05, 1.2 deg at -35, -33, -31, -29.5, nothing on the other side), set from DR3 positions before any DR4 motion was seen. Galaxy 1: as published in 2019 (spherical logarithmic halo, 225 km/s, their orbit). Galaxy 2: disc, bulge, flattened halo, Sun 8.122 kpc and 245.6 km/s, orbit refitted to the main stream (code/orbit2.py; spur not used).
Independent draws with weights, no Markov chain; four seeds per Galaxy (1 to 4), 400,000 prior draws and 240,000 around the hits each.
Agreement: the three along-pieces and the mean across-offset of part 1 (errors with 0.015 added) against the flyby's own values where it has a spur; agrees if the chance is above 0.0027. Second version: flybys with |dVr| < 1 km/s at phi1 = -33.7 only (Bonaca et al. 2020).
Quoted: the share as an order of magnitude with its lowest and highest value over the eight runs. Never as sigma. "Converged" only if the effective number of draws is above 100 in every run and the four seeds of a Galaxy agree within a factor of 3; if not, this is said and only the range is given. Median and 68 per cent range of offset and distance at -31.5 are quoted too.
Not quoted: masses, sizes and dates of the flybys that remain.
## 4. Not tested
Bar, Large Magellanic Cloud, Sagittarius, a parent dwarf galaxy, the cluster itself; nothing is said about dark matter as such.
## sha256
7daf8abd088c5e27e1927d5629b940ac98be3b34776206c0cef268606d8f5820  m2.py
1b5ae4875e519404838a8ad022146db245f80835eec6c9e8529c7cbe7cea99c0  fam2.py
6365e0c8dd0db196fb369616bc3bd96995102ef66056b830cb8d49ac91113cf6  gal2.py
c964e6001e4ee66ceb9bf49eded514399af98245d6161dd6e1f86f0c8928e0b3  dl_sim.c
4aeaacfd6353bb2a849ce355d1f5fb1d8255ebd553ec910705fe2c247b0f539d  orbit2.py
128abf693c532fee73db931d5b1f5f0faf1e53d8ac32809bc26084e3950d1923  dl_common.py
2e2b281945340512897e4ccd3b052f7b91c127c7cc644e19857377fe4e32da32  pull2.py
49e81f69e50770b4bf81e8704f74a4954a73c05e917acfccd47dd05f24dcff6e  orbit_modern.npz
fd93d099748e88e4b16bc0130ccece89511e99e8172ecd65ecbf05c8ed218f39  bonaca2019_fig4_points.json
9f7388fa40165b8095a6297e97286da3536d411f94f28fed7c45794d633d8ee9  log_orbit_bonaca2019.npy
