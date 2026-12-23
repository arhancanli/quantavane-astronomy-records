# Heartbeat stars at the times predicted by Gaia DR4

Preprint: [paper/paper.pdf](paper/paper.pdf), published as [doi:10.5281/zenodo.25568477](https://doi.org/10.5281/zenodo.25568477) on 23 December 2026; this is version 2 (24 December 2026). Table: [catalogue.csv](catalogue.csv) (96 stars: class A 62, class B 7, class C 27).

Heartbeat stars are pairs on stretched orbits; at closest approach tides squeeze them and the light shows a pulse. Gaia DR4 gives the moment, TESS shows the pulse.
**Earlier work with the same idea:** R. Flanagan, Zenodo 10.5281/zenodo.25091874 (11 December 2026) and 10.5281/zenodo.25139782 (13 December 2026); two of our stars (A45, A46) are in the second list. HD 45618 (our C26) was listed as a candidate by A. Ahuja, Zenodo 10.5281/zenodo.24737005 (2 December 2026).

**Changes against version 1:** the search did not cover all orbits based on velocities, as version 1 said: 879 orbits of four rarer types (SB1ScanAngleK1, SB1ScanAngleK12, EclipsingSpectroSB1, SB2ScanAngleK12) were left out. The text on the fit quality (`gof`) and on the quality flags of the light curves is corrected, and HD 45618 (C26) is marked as listed before. All stars and classes are the same.

`code/`: the search (`select230.py` is the rule that chose the 230 tested stars); `second-program/`: the separately written check, its frozen rule, the blind lists and the keys opened afterwards; `results/`: results for all tested stars, including those that failed.
