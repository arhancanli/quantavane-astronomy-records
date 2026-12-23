<!-- The rule as it was closed on 24 December 2026, 02:44 +0400, one minute before the main number was computed. Three small changes for this copy: this note,
the working title in the first line, and parts of control K1, which concern the old catalogue itself and another test on it that is not part of this paper, left out at the marks [...].
The program of K1 is not in this package either.
The checksum in RULE.sha256 belongs to the complete file, which is kept. Nobody outside saw it at the time. Program names of that day: bf_lib, bf_samples, bf_run;
here first_lib, first_samples, first_run (only names and paths changed); check2 = the second program. -->
# RULE (written 24 Dec 2026, 02:45 +0400, before any later distance was compared with a direction)
QUESTION. Watkins et al. 2023 (MNRAS 524, 1885; arXiv 2302.02028, Table 1) measured with CosmicFlows-4 (CF4) that the sphere of radius 200 Mpc/h around us moves at 419 +- 36 km/s toward galactic l 298 +- 5, b -8 +- 4 (150 Mpc/h: 387 +- 28 toward 297 +- 4, -6 +- 3), chance 0.00021 percent in the standard model. Do supernova distances that are not in CF4 carry this printed flow? Nothing of the flow is fitted again.
## What I knew
Read: abstract and conclusion of Do et al. 2026 (2606.17142: speeds of 100 to 400 km/s from the Hawaii supernovae, all consistent with the standard model; their directions and tables NOT read); abstract of Nusser and Tully 2026 (2608.14265, CF4 itself: 2.3 sigma, 6dFGS favours large, supernovae and SDSS small); that ZTF announces a dipole paper for its next release (2601.11139, simulations only). Seen by accident: Hubble residuals of four Hawaii supernovae in table heads. NOT seen: any dependence of ZTF, Hawaii or CSP-II distances on direction. My noise fit leaves the flow free and does not print it.
## Later samples (tables of the authors)
ZTF second release (Rigault et al. 2025, SALT2 light-curve numbers): snia-cosmo, their two quality flags, |x1|<3, -0.2<c<0.3, errors x1<1, c<0.1, t0<1 d, redshift from the host galaxy (z_gal).
HSF = Hawaii Supernova Flows DR1 (Do et al. 2025), table salt_fits.dat, their distance moduli as printed.
CSP2 = Carnegie Supernova Project II (Uddin et al. 2024), B band, subtype Ia, stretch>0.5, B-V<0.5, quality>0.5.
Removed: every supernova within 2 arcmin and 600 km/s of a CF4 galaxy that has a supernova distance; Hawaii supernovae that are also in ZTF; Milky Way E(B-V)>0.2. Main range: CMB redshift 0.015 to 0.0678 (200 Mpc/h). Counts: ZTF 676, HSF 112, CSP2 79, together 867. CF4 galaxies at the same places have other (Tully-Fisher, fundamental plane) distances: the measurements are independent, the structures of course the same.
DESI fundamental plane and Tully-Fisher (2512.03226, 03227) are NOT public yet (their data statement; checked on the Amazon copy 24 Dec): not used. TITAN (ATLAS supernovae) not public. Pantheon+ is in CF4: not used.
## From distances to velocities
Everything in magnitudes at fixed observed redshift (errors are Gaussian there, no log-normal bias; redshift gives the place, so the Malmquist effect of places is small). Residual = magnitude - flat LCDM (0.3111) - own zero point of EACH survey - own slope with redshift of each survey (catches selection and a local void) - own light-curve terms of ZTF and CSP2 (stretch, colour, host mass). A velocity v changes it by -F v, F from the redshift-distance relation. No survey is compared in zero point with another one: a different calibration north and south cannot make a flow.
## Hypotheses
CLAIM: every place moves with the printed vector; on top the differences that the standard model gives inside a sphere whose mean flow is known to 36 km/s per component (linear theory, Planck 2018), 200 km/s random.
ORDINARY: no mean flow, only the flows of the standard model (same covariance, not conditioned), 200 km/s random.
Zero points, slopes and light-curve terms are integrated out with flat priors, the same in both. lnB = ln of the ratio CLAIM to ORDINARY.
Second number, for people: speed of the 200 Mpc/h sphere along the printed direction by the minimum variance method (Peery et al. 2018, the method of the claim), printed value 419; its error holds noise and window.
Third: three fixed patterns with 300 km/s random only: zero, printed vector, the galaxy map 2M++ (Carrick et al. 2015, external flow included; that flow was fitted to distances of which many are in CF4): ln likelihoods side by side. The map predicts 150 km/s along the printed direction for these places.
## Verdict (main sample only)
HOLDS: lnB > 3 and the speed within 2 joint errors (mine and 36) of 419. FALLS: lnB < -3 and the speed more than 2 joint errors below 419. Else CANNOT TELL. 'Falls' would mean: these distances do not carry the printed flow; it would not prove the standard model.
## Controls
K0 rms flow of a sphere, linear theory: 166 and 134 km/s (printed expectation 139 and 120, defined differently: noted, not a pass mark).
K1 PASSED before freezing (old data): the printed recipe [...] on the public CF4 groups gives 420 toward (298,-3) for 200 and 394 toward (294,+1) for 150 Mpc/h. [...]
K2 artificial skies, same places and errors, 500 each, DONE: with the flow: holds 0.774, falls 0.004, cannot tell 0.222; ordinary: holds 0.004, falls 0.834, cannot tell 0.162; half the flow: 0.17, 0.20, 0.63. Mean recovered speed 416, 4 and 212; error of one sky 102. A verdict is therefore possible in about 8 of 10 cases and wrong in about 1 of 200. One survey alone: ZTF 0.60 and 0.71, HSF (223, with those also in ZTF) 0.50 and 0.63, CSP2 no power.
K3 scatter of the Hubble diagram: 0.16, 0.15, 0.17 mag, light-curve terms of usual size: passed. K4 redshifts of 132 supernovae common to ZTF and HSF agree (median 3 km/s): both heliocentric: passed.
K5 mean of B over ordinary skies must be near 1 (property of a true ratio), checked by the second program.
## Reported in any case
R=150 vector for z<0.0506; each survey alone and left out; HSF with the other fitter; z<0.06; z>0.023; no slopes; all redshift sources; dust cut off or at 0.05; random motions 100 and 350; shells 0.015-0.035-0.05-0.0678-0.1; halves of the sky (ahead and behind, galactic, declination); ZTF before and after 1 Nov 2019 (its detector change).
STRONGEST DOUBT. ZTF sees declinations above -30 only and the printed direction is declination -70: for ZTF the flow is a gradient with declination, which a calibration error that depends on height above the horizon imitates. Test V7: a free dipole of constant magnitude along the same axis beside the flow (a flow falls as 1/distance, a calibration error does not).
The main number is computed once. Program code/bf_run.py, mode real; a second program is written separately (check2).
