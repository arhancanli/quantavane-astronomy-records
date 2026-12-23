# Heartbeat stars at the times predicted by Gaia DR4

Preprint: [paper/paper.pdf](paper/paper.pdf), version 3 (24 December 2026); version 1 was published on 23 December 2026 as [doi:10.5281/zenodo.25568477](https://doi.org/10.5281/zenodo.25568477), version 2 as [doi:10.5281/zenodo.25582395](https://doi.org/10.5281/zenodo.25582395). Table: [catalogue.csv](catalogue.csv) (96 stars: class A 61, class B 7, class C 28).

Heartbeat stars are pairs on stretched orbits; at closest approach tides squeeze them and the light shows a pulse. Gaia DR4 gives the moment, TESS shows the pulse. For 47 of the 61 class A stars a tide fits the light better than light and heat of the companion; for the other 14 the light alone does not decide.

**Earlier work with the same idea:** R. Kadlec, Zenodo 10.5281/zenodo.24698348 (30 November 2026; our A2, A57 and A58 are in the table, but not as heartbeat stars); A. Ahuja, 10.5281/zenodo.24737005 (2 December 2026; C26 is a candidate there); R. Flanagan, 10.5281/zenodo.25091874 and 10.5281/zenodo.25139782 (11 and 13 December 2026; A45 and A46 are in the second list); D. Jimenez Alba, 10.5281/zenodo.25386880 (18 December 2026; A38 has a tidal signal in a table there).

**Changes against version 2:** the inspection by eye had used pictures that make scrambled curves look clear. It was repeated blind with pictures without a model: none of 71 scrambled curves and none of 30 shifted copies was called clear, and all stars of classes A and B were. The deposits of Kadlec and Jimenez Alba are now cited. TIC 5370235 (A23) moved to class C (C28) because the two programs do not agree on it. A test of light and heat of the companion is new. The numbers of all other stars are unchanged.

**Changes against version 1:** the search did not cover all orbits based on velocities, as version 1 said: 879 orbits of four rarer types were left out. The text on the fit quality (`gof`) and on the quality flags of the light curves was corrected, and HD 45618 (C26) was marked as listed before.

`code/`: the search (`select230.py` is the rule that chose the 230 tested stars; `make_paper.py` makes the tables, numbers and figures; `check_numbers.py` counts them again from the table); `second-program/`: the separately written check, its frozen rule, the blind lists and the keys opened afterwards; `second-look/`: the blind inspection of version 3, the test of light and heat, and the tests of A2, A57 and A58; `results/`: results for all tested stars, including those that failed.
