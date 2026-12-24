# RULE, check3: do ground velocities follow the Gaia DR4 orbits of our 256 published heartbeat stars? (24 Dec 2026, before the rerun)
NOT BLIND, said openly: the results of the first run (hb/result.csv) and of four stars (check2) were known. The cuts below are chosen on physical grounds, the same for all stars; the control with foreign orbits says what they are worth.
Data: the survey tables on disk (data/vz2, taken this morning from the VizieR mirrors, which have no robots file): APOGEE DR17 visits, LAMOST DR11 medium and low resolution, GALAH DR4, RAVE DR6. Orbits: gaiadr4.nss_two_body_orbit (data/orbits.csv), period within 0.2 per cent of our table; nothing refitted.
## What counts as a usable night
- APOGEE: velocity present, signal to noise 20 or more, none of the flag bits 3, 18, 19, 20, 22 (very bright neighbour, bad combination, rejected, suspect, failed); not more than one peak (Ncomp under 2) for a star with one set of lines in Gaia.
- LAMOST medium: single exposures (coadd 0) with signal to noise 10 or more and pipeline flag 0; velocity RVlasp1, else RVbr1; median of the night. If there are none: the co-added spectrum under the same cuts. Out if the blue and red arm differ by more than 20 km/s.
- LAMOST low: signal to noise in g 20 or more; velocity RV (LASP), else z of the A star table.
- GALAH: signal to noise (CCD 2) 30 or more, one peak. RAVE: signal to noise 20 or more, printed error 5 km/s or less.
- MOONLIGHT, all surveys: out if signal to noise is under 30, the Moon is within 3 days of full, and the velocity is within 10 km/s of the Earth's own motion towards the star.
- Times: APOGEE JD; LAMOST medium from the local minute minus 8 h; RAVE middle of start and end; GALAH MJD. LAMOST low prints only the date: LAMOST can point only near the meridian, so the time is the transit of the star at 117.58 degrees east in that night, error 0.06 d (to be checked on the medium spectra, whose times are known).
## Errors
Printed error, in squares with: floor of the survey (cool / hot or broad): APOGEE 0.5/2.5, LAMOST medium 1.5/4, low 5/9, GALAH 0.5/2.5, RAVE 2/5 km/s; the spread of the prediction from the printed errors of all six orbit elements (300 draws, no correlations: rather too wide); the time error. Hot or broad: above 7000 K in our table, or v sin i above 60 km/s in any survey. Centre velocity: one free shift per star with the prior 0 +- 2 (cool) or 0 +- 4 km/s (hot or broad).
Zero point: per survey and per kind (cool, hot) where 8 or more stars exist, else per survey: median over STARS (not nights) of the star's median of measured minus predicted, single-lined stars.
## Verdict per star. X = smallest sum of squares over the centre shift, n nights
q = chance of a larger X if the orbit is right (chi-square, n degrees). p = share of 1000 even shifts of the orbit's clock that fit as well or better.
- FOLLOWS: 2 or more nights, q at least 0.01, p at most 0.02, and the predicted velocities of the nights spread by 3 or more errors.
- FOLLOWS, CENTRE MOVED: 3 or more nights, the same with a completely free centre (n-1 degrees), while the centre prior is broken.
- LEANS: q at least 0.01 and p at most 0.10.
- AGAINST: 2 or more nights and q under 0.001. DOUBT: the same with one night only. One night can never confirm or kill.
- SAYS NOTHING: everything else, also stars whose nights were all cut (reason printed).
- Double-lined stars (SB2 in Gaia): a pipeline gives star 1, star 2 or a mean. Model: a v1 + (1-a) v2 with ONE a between 0 and 1 for the star, centre as above, degrees n-1. FOLLOWS needs 3 nights. AGAINST only if the velocity lies outside everything between v1 and v2 (q under 0.001) on 2 or more nights.
## Control and class
- Foreign orbits: the velocities of every star against the orbits of ALL other stars of its kind (own centre velocity, foreign errors): share that would FOLLOW, LEAN, be AGAINST by chance. If more than 2 per cent of foreign orbits FOLLOW, the word is not used.
- Slope of (measured minus centre) on (predicted minus centre): (a) all usable nights of single-lined stars, (b) only the changes inside each star (centre free). Error from 2000 draws of whole STARS, not nights.
- Share of wrong orbits w: each star's likelihood is (1-w) x right orbit + w x mean over foreign orbits at random clock shifts; single nights may be bad with a chance of 5 per cent (then error 30 km/s). Report the middle and the 95 per cent upper limit. Test: 10 per cent of the stars get a foreign orbit on purpose; the method must find 10 +- 6 per cent.
- After the verdicts, support only: the same with APOGEE's suspect visits (bit 20 only, error 6 km/s) put back.
## For every AGAINST and DOUBT star
Look at every night by hand; the pulse in the light: period and time against Gaia, own tide fit at the Gaia clock against 31 wrong clocks; sentence for the public page; stays or leaves. A star leaves only if the light pulse itself fails.
