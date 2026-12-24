# The direction test of wide star pairs with Gaia DR4

Does the relative motion of two distant stars depend on the direction of the Milky Way's pull? Newton says no. QUMOND, one common
form of MOND, says yes, by a small and known amount. This folder has the paper, the pairs and the programs. The result: the effect
predicted by QUMOND is disfavoured at 2.4 to 3.1 standard errors, but not excluded; Newton's law fits. It is one test of one form of MOND,
not peer reviewed and not yet checked by anyone outside.

## Version 2 (24 December 2026): what changed
Version 1 said that stars in the DR4 table of non-single stars were left out. The table used, `gaiadr4.nss_multiplicity`, lists stars with another star
within 4 arcseconds, not stars with an orbit. Version 2 also leaves out the 1,565 pairs (of 59,544) in which DR4 has a binary solution for a star, and every step
that depends on the pairs was run again. Amplitude A (0 Newton, 1 QUMOND), in brackets the distance from QUMOND in standard errors:

| | version 1 | version 2 |
|---|---|---|
| pairs | 59,544 | 57,979 |
| no pole term | +0.32 +- 0.25 (2.7) | +0.37 +- 0.26 (2.4) |
| pole term free | -0.08 +- 0.31 (3.5) | 0.00 +- 0.32 (3.1) |

## Files
- `paper.pdf`: the paper.
- `pairs.csv.gz`: all pairs. The rows of version 1 are unchanged; there is one new column, and new rows (sample 3). Put it into a folder `data/` next to `code/` before running anything.
- `rule_frozen.md`: the rule as written before the result was opened, with its amendments. SHA-256 314a65b8d83801fceecf06c084c433043bacf314fdf37917904325af6af198ac.
- `sealed_result.json`: the first result as sealed. SHA-256 1381aba4407eb5c93ada35936813c9dbdced3beab85d3b78aa613c2989671d93. It
  belongs to the first version of the simulation, which had an error; see the paper.
- `programs.zip`: the programs (`code/`), the source of the paper (`paper/`) and the result files (`out/`, small ones). On GitHub the same files stand unpacked in `code/`, `paper/` and `out/`.
- `simulations_1.zip` to `simulations_5.zip` (only in the Zenodo record): the simulated orbits and artificial skies (`out/`, large files). `code/simulate.py` and `code/mocks.py` make them again.

## Columns of pairs.csv.gz
`sample`: 0 wide pairs (u > 0.5), 1 new close pairs (0.12 < u < 0.42, the main control), 2 old close pairs (200 to 1000 AU),
3 wide pairs with another star within 4 arcseconds of one of the two (new in version 2, not used in the main result).
`source_id_1`, `source_id_2`: Gaia DR4. `l_deg`, `b_deg`: Galactic position of the middle. `distance_pc`. `separation_au`: on the sky.
`mass_msun`: both stars together, from their brightness. `u`: separation in units of sqrt(GM/a0), a0 = 1.2e-10 m/s2.
`pa_separation_deg`: direction from star 1 to star 2, from Galactic north towards increasing l.
`v_along_kms`, `v_across_kms`: measured relative velocity on the sky along the separation and across it (90 degrees from it towards k x n,
k = line of sight, n = separation). `var_along`, `var_across`, `cov`: its error, km2/s2. `rv_term_kms`: extra error from the radial velocity.
`dr4_binary` (new, last column): 0 if no star of the pair has a binary solution in DR4, else the sum of 1 (astrometric: orbit or acceleration), 2 (spectroscopic:
orbit or trend) and 4 (eclipsing). The programs use pairs with 0; `direction.read(sample, binaries=True)` gives the sample of version 1.
`R_chance`: chance-alignment value from the catalogue of El-Badry, Rix and Heintz (2021). `frozen`: 1 if the pair is in the sample of version 1.
`v_over_vN`, `error_over_vN`, `pa_velocity_deg`: values of the frozen analysis, after random noise was added along the short axis of the
error ellipse to make it round (one random draw). `direction.read(sample, seed)` makes other draws.

## Running
Python 3 with numpy, scipy and matplotlib, and a C compiler. Unpack all zip files into one folder; they make `code/`, `out/` and `paper/`. Put `pairs.csv.gz` into
`data/`, and `rule_frozen.md` and `sealed_result.json` beside `code/`.
1. `code/fit.py`: the result, controls, splits (a few minutes; uses the tables in `out/`).
2. `code/simulate.py main 0 1`: one run of the orbit simulation. `code/test_orbits.py`: energy and angular momentum.
3. `code/mocks.py main 0.25 100`: artificial skies, for the calibration.
4. `code/twobody.py`: the QUMOND force between two bodies.
5. `code/second_program/run.py`: the second program on the same table (its own geometry of the field, statistic, errors and simulation).
6. `code/check_numbers.py paper/paper.tex`: compares the numbers in the paper with the output.
`code/make_pairs.py` shows how the columns of `pairs.csv.gz` follow from the Gaia rows (ESA archive, tables gaiadr4.gaia_source and
gaiadr4.nss_multiplicity) and lists the cuts. `code/binary_stars.py` shows how the archive was asked for binary solutions. Files ending in `_v1` in `out/` belong to version 1.

## Licence
CC BY 4.0. Gaia data: ESA/Gaia/DPAC. Pair catalogue: El-Badry, Rix and Heintz 2021, doi:10.5281/zenodo.4435257.
