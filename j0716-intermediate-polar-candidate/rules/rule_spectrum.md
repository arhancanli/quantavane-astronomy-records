# What will count, written before the spectrum of the star is opened
Star: Gaia DR4 5589261737965864832. Data: mean BP/RP spectrum of Gaia DR4 (MEAN_SPECTRUM_XP), calibrated with the instrument model of the official package GaiaXPy 3.0.0 (release dr4, basis "basic", input correction on, all basis functions, 336 to 1020 nm in steps of 2 nm). Every comparison star goes through the same program. The file of the star is on disk since 03:50, unopened (only its column names were printed). The windows below were chosen on comparison stars alone.
Known before (from papers, so not blind): class DQ with P = 1.00 in Vincent et al. 2024 and no fitted temperature; synthetic magnitudes u 18.22, g 18.25, r 18.19, i 18.05, z 18.02; the 20 other stars called DQ without a fit are all listed as cataclysmic variables. So I EXPECT emission lines; that is why the reading by eye is done with names hidden.
## Comparison stars
Intermediate polars, polars, dwarf novae (Ritter and Kolb; G near 18), 20 "DQ without fit" of Vincent et al., and white dwarfs with a class given by eye from SDSS spectra (Gentile Fusillo et al. 2021): DQ, DA, DC, DB, and CV. G 17 to 19 for the white dwarfs. Drawn by a fixed random seed; whoever has arrived when the rule is frozen counts, at least ten of each kind.
## Measure
Line index = mean flux in the line window / straight line through two side windows - 1. Windows: H alpha 648-668 nm between 610-632 and 676-700 (chosen on 61 comparison stars at 04:28: a random accretor lies above a random white dwarf in 97 per cent of pairs); H beta 478-494 between 458-470 and 520-540, for information only, because the bright gap between the carbon bands of a DQ sits at the same place (the same test gives 58 per cent for accretors against DQ stars)
Zero point and scatter s (1.48 x median absolute deviation) come from all white dwarfs of the sample (DQ, DA, DC, DB). z = (index - median) / s.
False places without lines, same width: the H alpha pattern moved by -88, +62 and +130 nm. All must have |z| < 3 for the star; if not, no claim.
## Pass marks
1. HYDROGEN EMISSION, FIRM: z(H alpha) >= 5, the index is above that of at least 99 per cent of the white dwarfs, above 5 formal errors (full covariance), and my reading by eye without names says "emission".
2. HINT: 3 <= z(H alpha) < 5, or one of the conditions of 1 missing.
3. NO EMISSION SEEN: z(H alpha) < 3. Then the text gives the share of known accretors that also have z < 3.
4. CARBON: only if z(H alpha) < 3 AND the two-class test (CV against DQ, linear discriminant on the shape 400 to 800 nm, each star left out in turn) puts the star on the DQ side where at most 5 per cent of the accretors lie.
5. He II 468.6 nm: it blends with H beta at this resolution. Nothing will be claimed about it unless a control with strong He II (polars, UU Col) shows that the index can tell; default sentence: "cannot be decided".
Split test: the RP epoch spectra of the first and the second half of the visits must both show the H alpha excess if 1 is to be called firm; if the epoch data cannot tell even in a known accretor, say so and leave the test out.
## What may be said
1 allows: "the spectrum shows hydrogen emission, so matter is very probably falling in; it is not a DQ". It does not allow "intermediate polar": dwarf novae and polars look the same. It speaks against a helium binary (AM CVn), whose spectra have no hydrogen.
3 or 4 allows: title and abstract say that the spectrum does not support an accreting star.
## Reading by eye
At least 30 cards in random order, no names, no magnitudes, flux scaled. Marks: E emission at 656, N none, U unsure, and a guess of the kind. The file of marks is hashed before the key is opened. Reported: marks right for the known ones, and the mark of the star.
