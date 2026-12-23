# RULE: Hawking's area law in nine new mergers. Written 24 Dec 2026, 00:0x +04, BEFORE any horizon area of the nine was computed by anyone here.
## What was known when this was written (honest limits of the blindness)
The nine have been opened before for another question: ringdown/release lists the fractional change of the damping time and frequency of each. I have read those numbers. No area, before or after, was computed. To leave no room for choice, the two cuts are the LVK's own for GW250114 (arXiv:2509.08054). When this file was frozen I had seen: one test signal of GW250813 with five endings (code/t0.py) and one simulated signal of GW250331.
## Question
Is the horizon area after the merger, A_after, larger than the sum of the two areas before, A_before? y = ln(A_after/A_before). No growth: y = 0. Relativity: about +0.4 to +0.5 (area grows by about half). Change of area = exp(y) - 1.
## Sample
The nine of ringdown/RULE.md (chosen from catalogue values only), same public strain, H1 and L1. No event may be dropped.
## Program 1 (main), code/area.py
- BEFORE: samples earlier than 40 M before the peak only (M = total mass, detector frame). Time-domain likelihood with the sub-block of the noise covariance, so nothing later enters; the leak through the filters is measured with signals that differ only after the peak (must be below 0.1 in loudness). Aligned-spin 22-mode IMRPhenomT; free amplitude, phase, time per detector. Prior: component masses flat, spins isotropic. A_before = sum of 8 pi m^2 (1+sqrt(1-a^2)) with a = |measured aligned spin| for both holes: the SMALLEST spins, so the LARGEST area before: the hardest choice for the law.
- AFTER: samples from 10 Mf after the peak only, ONE damped tone, Kerr formula turns its frequency and damping into mass and spin and so into A_after. Prior flat in ln A_after and in the final spin (0 to 0.98), amplitude prior flat in the loudness of the tone: by construction noise alone favours neither growth nor shrinking.
- The peak time and Mf used for the cuts come from a relativity fit to everything (as at the LVK); they enter nothing else.
- One event: likelihood of y on a grid -1.5 to +1.5 (flat prior in y), averaged over the A_before draws.
- JOINT (main number): one common y for all nine: product of the nine likelihoods. Reported: median and 5 to 95 per cent, chance of y < 0 as a one-sided sigma z_B.
- Calibrated sigma z_C: simulated catalogues in which the area does NOT change (y = 0), twice: final spin 0 (the hardest to notice) and final spin as in relativity. z_C = (joint median - mean of the simulated joint medians)/their scatter, the smaller of the two.
- HEADLINE sigma = the smaller of z_B and z_C.
- Corrected change of area = joint y minus the mean error of the method on relativity signals, error = scatter of their joint medians and the uncertainty of the mean.
## Reported whatever they give
Start 7 and 13 Mf (also 5); cut at the peak itself instead of 40 M before (as Isi et al. 2021); spins with the LVK prior; prior flat in final mass and flat amplitude (LVK-like); hierarchical version (own y for each event, common mean and scatter); without each event; without GW250331_013448 and GW250727_180329; four near misses of the selection.
## What noise alone says
The same ring fit on stretches without a signal: chance of "growth" from pure noise with my prior and with the LVK-like prior (flat in final mass and spin, flat amplitude).
## Marks before opening
T1 GW250114 with the LVK's cuts and spin prior: published 4.4 sigma; mine between 3.4 and 5.5, and the relativity value inside my 90 per cent interval.
T2 GW150914 with the cut at the peak and one tone from 10 Mf: published 95 to 97 per cent; mine between 90 and 99.5.
T3 cover: true y inside my 90 per cent interval in 80 to 97 per cent of the relativity signals. If it fails, single intervals are quoted only as scaled.
T4 nine simulated events together with area cut by half (-50 per cent): joint chance of y<0 above 0.95 in at least 80 per cent of catalogues, both kinds of ending. For -20 per cent the rate is only stated, no mark (expected: weak).
T5 noise alone: mean chance of growth between 0.4 and 0.6 with my prior.
T6 leak below 0.1.
The expected headline sigma if relativity is right is computed from the simulations and written to POWER.md before opening.
## Verdict
HOLDS: headline 3 sigma or more. SUPPORTED: 2 to 3. UNDECIDED: below 2. AGAINST THE LAW: chance of y < 0 above 0.977 AND fewer than 1 in 100 relativity catalogues as low.
Consistent with relativity: the joint y inside the central 95 per cent of the relativity catalogues.
## Program 2
The first ringdown program's samples (its own waveform IMRPhenomXAS, frequency domain, own noise estimate; ringdown/release/data/first_program_events.npz, all 8,960 per event), in which masses and spins come from the whole wave and only the tone after the peak is free (dfreq, dtau flat). Each sample gives f and tau, so with the Kerr fits of Berti et al. A_after, and A_before; weights turn the prior into flat in ln A_after and final spin; samples with no Kerr hole are dropped. Same joint formula. Its 108 relativity signals give its lean and scatter. Not a test on the ring alone: it uses the plunge too. Mark: in at least 7 of 9 events each median lies inside the other's 90 per cent interval; the joint 90 per cent intervals overlap.
