Wed Dec 23 20:15:52 +04 2026
# Disk test (OGLE-IV Galactic disk fields, 2013-2024), frozen before any count of disk stars was made
Input: season phases of the scan of the OGLE-IV disk curves (one survey phase only, so no comparison between two cameras and no comparison with a catalogue period).
Usable: 0.5 < P < 1.6 d (test) or 0.2 < P <= 0.5 d (control); at least 6 seasons with a phase error below 0.03 cycles of P/2, covering at least 8 years; alias power ratio below 0.85; amplitude check 0.7 < Q < 1.5 as for the bulge.
Rate: parabola through the season phases (linear in phase, period and rate), phases unwrapped by nearest integer against the scan's own solution, errors = phase error and 0.003 cycles in quadrature, scaled by the scatter when chi2/dof > 1. Scatter about the parabola below 0.03 cycles.
Fast = |rate| > 3e-6 per year at 5 sigma. Counted: shrinking against lengthening. Second measure: every fast star with 0.5 < P < 1.6 d measured again from the raw curve with the season-shift code of the second program; confirmed = same sign, above 2.7e-6 per year, 5 sigma.
Prediction from the bulge: more shrinking than lengthening at 0.5-1.6 d. Pass: two-sided binomial p < 0.01 in the confirmed stars. Expected in the control: even within 2.5 sigma. If it fails, the paper says so.
