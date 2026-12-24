# Columns

"Strength" is the number A of the paper: 1 if that air is there, 0 if its pattern is not. "Excluded" is the one-sided Gaussian sigma at which A = 1 is excluded (Student's t, scatter between visits). Fit 3 is the main one.

**strength_per_visit.csv** every transit of e and b, for 6% methane at 1.5 bar and 1% carbon dioxide at 1 bar.
`fit3`, `fit3_error`: main fit, error from its own noise. `fit1`, `fit2`: the same weights on the spectra of fits 1 and 2; `own_error`: photon and red noise of that fit only, too small. `deposit_25069868`: the same weights on the per-visit table of D. Jimenez Alba (doi:10.5281/zenodo.25069868, CC BY 4.0). Values of planet b are in units of its own depth; times 0.679 they are in units of e. Visit names are programme-observation.

**strength_per_visit_all_versions.csv** fit 3, five kinds of air, eight versions. main; v1 flares kept, H-alpha as a term; v2 parabola in time; v3 weights blind to a constant and a slope only; v4 blind to the two other gases too; v5 plain bands; v6 only 75 minutes on both sides of a transit, white noise; v7 spot crossings cut as well.

**means.csv** means over groups of visits for every fit. "main" lines use the errors of each visit and the scatter; "plain mean" lines give every visit the same weight. `seen_sigma`: sigma by which A differs from 0.

**versions.csv** sigma of exclusion in the eight versions. `e all - mean b`, `pairs`: star corrected with the mean of b, or visit by visit.

**map_methane.csv** clear nitrogen air of 250 K with methane, all 19 visits. `weakest_of_18`: lowest of six versions times three ways to use planet b.

**named_airs.csv** single kinds of air, among them the best models of Glidden et al. 2025. `weakest`: lowest of six versions.

**other_reduction.csv** the methane and carbon dioxide patterns fitted to the combined spectra of M. Waqas and T. Hidayat (doi:10.5281/zenodo.24491465).

**spectra_per_visit.csv** light lost per channel. Fits 1 and 3: transit depth in ppm. Fit 2: depth minus the depth of the total light.

**mean_spectrum.csv** fit 3, weighted mean over visits, each visit's mean taken off; b not scaled.

**templates.csv** the patterns, ppm of extra light lost above the ground or cloud top.
