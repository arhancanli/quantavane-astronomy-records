# RULE (frozen before any O4c event was analysed), 23 Dec 2026
## Question
The LVK finds, up to January 2025, that the main tone (2,2,0) of merged black holes seems to ring slightly too long: fractional change of the damping time dtau = +0.07 (+0.06 -0.05) by multiplying posteriors, +0.09 (+0.13 -0.10) hierarchically, +0.11 (+0.09 -0.07) without GW250114; relativity (0) sits at the 98-99% quantile (GWTC-5.0 tests paper, arXiv:2607.19293, sec. 7.2, table 9). They ask for more events and for injection studies.
Q: does the excess come back in the events of the last part of the run (O4c, strain public since 16 Dec 2026), which that result does not contain?
## Sample (fixed from catalogue values and off-source noise only)
GWTC-6.0, false-alarm rate <= 1e-3 per year, H1 and L1 both in the catalogue's detector list, SNR >= 8 both below and above the ISCO frequency of the final hole (code/select.py). Result: GW250331_013448, GW250813_021200, GW251116_232221, GW250727_180329, GW251105_125919, GW250904_102208, GW251117_213833, GW250727_200148, GW250904_033307. GW250207_115645 is left out: the LVK has already published this test for it, and H1's calibration was uncertain. None of the nine is in the LVK's list of glitch-cleaned events (GWTC-6.0 paper, table 9).
## Measurement
code/model.py + run.py: IMRPhenomXAS (22 mode, aligned spins) with the LVK's own form of the deviation (only after the peak; ramps 10 M in frequency, 6.2 M in damping, read off pSEOBNRv4HM_PA); H1+L1, 20-1000 Hz, 4 s, Welch-median noise spectrum from the surrounding ~500 s without the event; free amplitude, phase and time per detector; priors as in the LVK test (uniform component masses, isotropic spins, volume prior, dfreq and dtau flat in [-0.8, 2]). Combination: product of the per-event (dfreq, dtau) posteriors (2-D kernel density), as the LVK's joint result. x = median of the combined dtau.
## Calibration by injections
Relativity-true signals like each event (same chirp mass +-3%, q drawn from q^2 on [0.5,1], small aligned spins N(0.05,0.12), same network SNR) added to real off-source noise of the same event, same code. Drawing one injection per event gives pseudo-catalogues; b = mean, s = standard deviation of x over them.
## Tests that must pass before the nine events are opened
T1 at least 12 of the 15 control events (published by the LVK) have my dtau median inside the LVK 90% interval.
T2 the true value 0 lies in my 90% interval for 80-97% of the relativity injections.
T3 injections with dtau = +0.3 give a combined value at least 0.15 above the relativity injections.
## Verdict on x
COMES BACK: x is above the 95% point of the relativity pseudo-catalogues. DISFAVOURED: x - b < 0.11 - 1.645 s. Both can fail: UNDECIDED, then the number and its error are the result. The power (chance of COMES BACK if the true value is +0.11) is computed from s and written down before opening.
## Secondary (not used for the verdict)
b for the 13 O4b control events (does the method itself make part of the published excess?); bias-corrected combination of the 15 controls + 9 new events; robustness: leave-one-out, H1 only / L1 only.
