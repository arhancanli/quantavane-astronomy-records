# Columns
Star names: J085453 = Gaia DR4 5524663853586024832, J195819 = TYC 3137-2851-1 = Gaia DR4 2072252760335820928. Years are decimal years. Empty = not measured. Changes in per cent are against the quiet years before the event.
- **stars.csv** Gaia DR4 values: position (degrees, epoch 2017.5), parallax and motion (mas, mas/yr), G and BP-RP (mag), ruwe (quality of the one-star fit, 1 is good), rv (km/s), temperature (K), surface gravity, radius (solar radii).
- **infrared_halfyear.csv** WISE/NEOWISE half-year medians of both programs: W1 = 3.4 and W2 = 4.6 micrometres (Vega magnitudes) with errors, n_exposures = single exposures used.
- **dust_by_visit.csv** second program, visits after the start: rise in both bands (per cent), extra flux (mJy), colour temperature with its 68 per cent range (K), light of the dust as a share of the star's light (per cent), Gaia visible rise at the same time, ratio of the two.
- **gaia_visible.csv** each Gaia passage: change and error in G, BP (blue) and RP (red), per cent.
- **velocities_TYC3137.csv** single Gaia velocities (km/s); gaia_outlier_mark = 1 were left out.
- **asassn_halfyear.csv** ASAS-SN half-year values after taking off the median of four quiet stars; band V, g, or both tied together; zero_level = what counts as zero; quiet_star_1 to 4 = the same number for each quiet star against the other three (this scatter is the error).
- **asassn_second_measurement.csv** the ASAS-SN half-year values of TYC 3137-2851-1 measured again with separate code (code/visible_and_later/asassn_second_measurement.py): change against the years before 2017.5 in per cent, after taking off the mean of four quiet stars; mean and scatter of those four.
- **spherex_TYC3137.csv** one line per SPHEREx picture: wavelength (micrometres), rise against the spectrum expected from 2MASS and AllWISE (fraction), scatter of the field stars, share of neighbours' light in the aperture. **spherex_J085453.csv** the same from the second program (rise as a fraction, error).
- **tess_TYC3137.csv** TESS sectors: change of the star and scatter of 18 similar stars (per cent). Shown only because it failed: the scatter is larger than the effect.
- **place_of_new_light.csv** offset of the new light from the Gaia star (arcsec), by program, method and band.
- **pictures_W2.csv** the 17 x 17 pixel pictures of Figure 2 (nanomaggies; 2.75 arcsec per pixel; star_x, star_y = place of the star). **neighbours.csv** other Gaia stars near them.
- **blind_test.csv** the 42 positions with their key: kind (claim, known, quiet, variable, neighbour, shuffled), verdict of the light curve, significance, last visit before and first visit after the jump, rises (mag), temperature (K), catalogue offset and error, verdict and offset from the pictures (arcsec). For three claims that are not published here only the verdicts are of use.
- **injection_test.csv** artificial bursts of 900 K on constant stars: size of the rise at 4.6 micrometres (per cent), magnitude (11 means 11 to 12), number put in, number found.
- **literature_values.csv** numbers in the text that come from other papers or from the notes of the programs, with the source.
- **numbers.json** the values quoted in the text.
