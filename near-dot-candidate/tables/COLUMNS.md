# What the columns mean

**strong_halpha_114.csv** - 114 compact near objects whose Gaia spectrum shows a very strong H-alpha line.
**Warning: this is not a list of little red dots.** Most of these objects are Seyfert galaxies or quasars reddened by dust, their own or that of the Milky Way. Of the thirteen with public sharp spectra nine are such galaxies. In about one case in ten the strong line may be another line than H-alpha, and the redshift is then wrong.
- `redshift_if_Halpha`: redshift if the strong line is H-alpha; from Gaia's spectrum, good to about 0.01
- `rest_width_A`: equivalent width of the line at the source, in Angstrom
- `rank_frozen_rule`: 1 and 2 as in `rules/RULE.md`, addendum 2; 3 = "red active galaxy", all others
- `W1_W2`, `W2_W3`: AllWISE colours; `gaia_variability_class`: empty = Gaia gives no class
- `ground_shape`: type in the DESI Legacy Surveys (PSF = point); empty = not covered
- `xray`, `radio`: entries in eROSITA, 2RXS, NVSS, RACS near the place; empty = none found, not a limit
- `known_name_SIMBAD`, `known_name_Milliquas`: with the redshift printed there; `public_spectra`: SDSS, BOSS, DESI, LAMOST spectra found; `verdict_from_sharp_spectrum`: our reading of them

**search_341_objects.csv** - all compact objects whose spectra were read. `gaia_false_redshift`: from Gaia's quasar program. `line_nm`, `line_width_nm`: place and equivalent width as observed. `line_height_over_ripple`: height over the ripple beside the line. `continuum_blue_over_red`: light on both sides of the line. `blue_light`, `uv_light`: light at 0.60-0.715 of the line wavelength and at 404-470 nm, divided by the light beside the line. `second_line_ratio`: (H-beta + [O III]) / H-alpha.

**sharp_spectra_verdicts.csv** - 24 objects of the search with public sharp spectra, also some that are not among the 114. `beta_uv`, `beta_opt`: slopes of f_lambda below 370 nm and between 405 and 690 nm at the source; `NeV_sigma`: strength of [Ne V] 343 nm. One automatic program; for J2348+4012 use the paper instead.
**redshift_check.csv** - objects with a printed redshift against the redshift from H-alpha in Gaia's spectrum.
**w2w3_known_objects.csv** - infrared colours of near dots in papers, of SkyDex entries and of 150 infrared-red Seyferts from SIMBAD.
**photometry.csv** - magnitudes as printed in the catalogues (VizieR names); A = J2348+4012, B = J0517-5512. AB for ugrizyY and GALEX, Vega for JHK and W1-W4.
**dust.csv** - extinction of the Milky Way from Gaia's own map (TotalGalacticExtinctionMapOpt), E(B-V) = A0/3.1.
**fits_halpha.json** - all fits of the three LAMOST spectra: `shape` of the broad line G (one Gaussian), GG (two), L (Lorentz), E (exponential); `kind` none, nii, abs; `masked` with, without (pixels masked by LAMOST left out), nosky (the pixels on the sky line left out too); `vabs`, `ev` velocity of the dip and its error in km/s; `EWabs_A` its width.
**blind_key.json, blind_verdicts.json** - the look by eye: number of the picture, object, group; verdict D dot-like, F far quasar, B blue emission galaxy, N nothing or other.

**../data**: `lamost_*.csv` the spectra as in the LAMOST files (DR8 v2.0), `lamost_headers.json`; `gaia_spectra.csv` Gaia's spectra of five objects on a wavelength grid; `gaia_coefficients.jsonl.gz` the coefficients of all spectra read; `list_456.csv` the list searched (column names as in Gaia's tables: zq redshift_qsoc, pls and pms parallax and motion over error); `neowise_A.csv`, `ztf_A.csv`; `chart_stars.json`.
