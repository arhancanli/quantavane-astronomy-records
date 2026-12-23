# The Milky Way step of the SH0ES 2022 distance ladder with Gaia DR4 parallaxes

Astronomers measure how fast the universe expands (the Hubble constant, H0) with a ladder of distances. One of its first steps uses pulsating stars, Cepheids, in our own Milky Way, whose distances come from the Gaia satellite. In December 2026 Gaia published better distances (parallaxes). Here only this one step of the published SH0ES 2022 ladder is redone with them. Everything else is taken as published.

**Result.** H0 = 72.7 +- 1.0 km/s/Mpc with all three anchors of the ladder and 72.3 +- 1.2 with the Milky Way alone, against 73.0 with the older Gaia parallaxes. Depending on how much leftover error of the Gaia parallaxes is allowed, the first number lies between 72.5 and 73.1. The new parallaxes alone do not remove the disagreement with the value from the early universe (67.4 +- 0.5).

**What it is not.** It is not a new distance ladder and not new evidence for the disagreement: supernovae, the Large Magellanic Cloud, NGC 4258, the photometry and its corrections are those of the SH0ES team, and any error there is still inside.

**Main doubt.** Are the corrected Gaia parallaxes of bright stars still slightly too large? Our tests with star clusters say no, but they cannot see an error that all stars of a cluster share. A paper of the Gaia collaboration finds 14 micro-arcseconds for Cepheids (H0 would be 72.2), and a test with bright double stars finds 27 to 45 (H0 would be 71.3 to 70.3, if this held for Cepheids). The first is neither shown nor excluded by our tests. Two programs were written; their quoted values differ by more than the limits fixed beforehand, because one allowed for a systematic error of 3 and the other for 5 micro-arcseconds. We quote the one with 5. The paper lists the control that failed, the leaks of the hidden number and the repairs.

Preprint, not peer reviewed. Nobody outside has checked it yet.

**Version 2, 24 December 2026.** Changes against version 1: the paper now tells all cuts of the programs (fit quality of giants, cluster members and quasars, the limit of five errors for quasars, members to G = 17.5 in the Cepheid clusters). No number has changed.

## Files
- `paper.pdf`, source in `tex/`
- `data/results.csv`: H0 for every treatment in both programs
- `data/cepheids_hst.csv`: the 65 Cepheids with both sets of parallaxes, corrections and residuals; `cepheids_hst_cov_dr3.csv`, `cepheids_hst_cov_dr4.csv`: their correlated errors
- `data/cepheids_in_clusters.csv`: the 34 Cepheids in 28 clusters, with the cluster parallaxes of both releases, which stars were used and why others were not
- `data/giants_dr3.csv`, `giants_dr4.csv`, `giants_dr4_program1.csv`: red giants against the faint members of their clusters
- `data/gaia_source_differs.csv`: HST Cepheids for which the main DR4 table does not hold the ordinary solution
- `data/quasars_by_latitude.csv`: mean corrected parallax of quasars
- `data/numbers.json`, `data/typed_numbers.csv`: every number of the paper and where it comes from
- `data/outputs/`: what the programs print
- `COLUMNS.md`: meaning of all columns
- `rule_program1.md`, `rule_program2.md`: the rules written before the results were opened, with all later notes, unchanged (they contain two statements that the paper corrects, see its section 7)

## Quick check
`python code/h0_from_tables.py FOLDER` needs numpy, scipy, astropy and the three SH0ES files `ally_...`, `alll_...`, `allc_shoes_ceph_topantheonwt6.0_112221.fits` from https://github.com/PantheonPlusSH0ES/DataRelease in FOLDER. It goes from the tables to H0 in about 40 lines and gives 72.72 +- 1.00 and 72.32 +- 1.17. With `0 100000` added it drops the prior on the shift (72.48).

`python code/check_numbers.py` compares every number of the paper with the files.

## Full run
Set the variable WORK to a folder with `program1/`, `program2/` and `vendor/`. `vendor/esa_pbc` is ESA's code https://github.com/esa/gaia-dr4-parallax-bias-correction, `vendor/zero_point` is https://gitlab.com/icc-ub/public/gaiadr3_zeropoint; neither is copied here. The SH0ES matrices go into `program1/`.
- First program (`code/program1`): `get_members.sh`, `select_stars.py`, `fetch.py` collect the data; then `cluster_zp.py dr3`, `cluster_zp.py dr4 unblind`, `ceph_vs_cluster.py dr4`, `h0.py unblind`, `extras.py`, `mock.py`; `../program1_with_5uas.py` was written after the opening.
- Second program (`code/program2`): `fetch*.py` collect the data; then `a2.py` (Cepheids and clusters), `b2.py` (giants), `c2.py` (fit and matrices), `fin.py` (all results), `extra.py`, `after.py`. Files ending in `_v1` are the versions before the change noted in the rule.
- `make_tables.py`, `make_numbers.py`, `make_figures.py` write the tables, numbers and figures.

The input tables of Riess et al. (2021, 2022b) were read from the text of the papers; the numbers used are in the tables here.

## Sources
Gaia DR3 and DR4 (ESA/Gaia/DPAC). HST photometry and ladder matrices: Riess et al. 2021, 2022a, 2022b (SH0ES). Clusters: Cantat-Gaudin et al. 2020, Hunt and Reffert 2023, Cruz Reyes and Anderson 2023 (VizieR). Licence of our tables and text: CC BY 4.0. The work was done with the help of an AI system, as stated in the paper.
