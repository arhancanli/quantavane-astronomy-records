# Columns
All days are Julian days minus 2450000 (heliocentric for OGLE, barycentric for Gaia).
- `tables/season_times.csv`: mean day and year of the season; number of the orbit; day of the deeper minimum nearest to the mean day; its error in days (with the extra error of 1.2 minutes); observed minus calculated for the constant period, minutes; number of points.
- `tables/primary_symmetry_times.csv`: first and last year; points near the deeper eclipse; mean day; middle of the eclipse minus the constant period, minutes; error, minutes.
- `tables/season_periods.csv`: season; period and error published in 2017 (read from the figure); our period for the real star with nine waves; the same for an artificial star of constant period without noise; mean and scatter of 200 trials with noise. Days.
- `tables/season_periods_by_waves.csv`: number of waves; slope of the seven season periods in days per year for the real star, for the artificial star without noise, mean and scatter of 200 trials; how many of the 200 are steeper than the published value; root mean square difference between our periods and the published ones, days; chi square of that difference.
- `data/gaia_g.csv`: day; G magnitude minus the median; its error; flux and error (electrons per second).
- `data/published_2017.csv`: mean day, period and error of the seven points in Figure 2 of Pietrukowicz et al. 2017, read from the published figure (reading error about 0.00001 d).
- `data/quoted_numbers.csv`: numbers in the text that are not measured here, with their source.
