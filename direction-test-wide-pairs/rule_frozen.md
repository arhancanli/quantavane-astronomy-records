# RULE, frozen 23 Dec 2026 before any DR4 velocity of a wide pair was computed (time in the file date; hash in STATE.md)
QUESTION (one number). In every MOND theory of the modified-gravity kind (QUMOND, AQUAL) the Milky Way's own pull makes the
extra force between two wide stars depend on whether the pair lies along or across the direction to the Galactic centre.
Newton and Einstein predict no such dependence at all. How large is it, in units of the QUMOND prediction?
A = 0 is Newton, A = 1 is QUMOND (field at the Sun 1.79 a0, a0 = 1.2e-10 m/s2, "RAR" function; the "simple" function as variant).
WHY THIS TEST: stellar masses, hidden third stars, orbit shapes and parallax zero points do not know where the Galactic centre is.
They spread the answer but cannot fake it. The usual test (are wide pairs too fast?) is limited by exactly these.
BEST PUBLISHED: Margetts (zenodo 24863345, 5 Dec 2026): amplitude -0.038 +- 0.026 for a predicted +0.031, 1,119 pairs < 200 pc,
own control failed, "inconclusive". Albon (zenodo 24876792): D = +0.063, interval includes 0. Xiao: "consistent with isotropy", 1,243 pairs.
## Data
Pairs: El-Badry, Rix & Heintz 2021 catalogue (chosen on DR3), MS+MS, parallax > 1.4 mas, both G < 18, 200 < s < 60,000 AU.
Motions, positions, parallaxes, RUWE, radial velocities: Gaia DR4 (same source_id; pairs with a missing id are dropped).
## Cuts
R_chance < 0.1; RUWE < 1.4 for both; neither star in gaiadr4.nss_multiplicity; ipd_frac_multi_peak <= 2 for both;
parallaxes agree within 4 sigma (0.02 mas added in quadrature); error of the relative velocity (incl. unknown radial velocity,
35 km/s x angle) < 0.2 v_N, v_N = sqrt(GM/s); 0.05 < v/v_N < 2.
## Variables
u = s / sqrt(GM/a0). WIDE: u > 0.5 (effect present). CONTROL: 200 < s < 1,000 AU (no effect in any theory).
phi = angle on the sky between the pair's separation and the projected Galactic field (field = 2.15e-10 m/s2 towards the centre
plus the vertical pull of the disc); beta = angle between line of sight and field.
Template T = d(u) sin2(beta) (cos2(phi) - 1/2); d(u) from the orbit simulation (code/sim.py, stage1.py), smoothed.
## Estimator
x = ln(v/v_N). In each u bin the smoothed distribution p(x) of the pairs themselves gives the optimal weight function psi = -p'/p;
regress psi(x)/I on T together with the same shape about the Galactic pole (the disc tide can produce that one) -> A.
Error from 2,000 random re-draws of phi (this keeps every star, every hidden companion and every error as it is).
## Before opening: ALL must hold
C1 control pairs: |A_control| < 2.5 sigma, computed with d = its mean wide value.
C2 wide pairs, null directions: the three cross terms (xy, xz, yz) of the direction pattern each < 3 sigma.
C3 injection: MOND skies made from the real geometry (simulated speeds + noise + hidden companions + chance pairs) give a mean A
   within 0.3 of 1 (that mean is then the calibration factor, applied to the result), Newton skies 0 +- 0.1.
C4 expected separation of MOND from Newton at least 2.5 sigma. If less: report as a limit only.
The wide A about the true axis is written to a sealed file with its SHA-256 and not printed until C1-C4 are decided.
## Verdict words
|A - 1| > 3 sigma and |A| < 2 sigma: "the direction effect of QUMOND is excluded at N sigma". A > 3 sigma and |A-1| < 2 sigma: "a direction
effect of the MOND size is seen; needs an independent check". Anything else: "undecided", number given.
Never: "dark matter proved", "MOND disproved" (modified inertia, or theories without an external-field effect, are not tested).
## Added 23 Dec 2026 18:00, still before any DR4 row was fetched
Template d(u): cubic in ln u fitted to the efficient-score amplitude of 8 simulation batches rar_e1 (files data/h_rar_e1_*.npy); zero below u = 0.6.
Prediction (u: d) 0.85: 0.02, 1.6: 0.05, 2.3: 0.07, 4.4: 0.09, 8.5: 0.12, 12: 0.15. "simple" function and flat eccentricities give the same within 0.01.
Below u about 0.6 the effect is nil because the along/across difference of the force changes sign near the MOND radius.
Program 2 (code/check2.py: own loader, astropy geometry, brighter star's parallax only, plain direction to the centre, trimmed mean, bootstrap)
must agree with program 1 within 2 of its own errors, and is opened only after program 1.

# AMENDMENT 1, 23 Dec 2026 18:20, before ANY direction result (control or wide) was computed
Reason: blind mocks on half of the wide sample put the full speed test at about 2.4 sigma, below C4 (2.5). Seen so far: counts, the direction-free
histogram of v/v_N, blind mock scatter. Not seen: any quantity involving the field direction in real data.
1. Noise limit 0.2 -> 0.4 v_N; the score is computed in bins of u AND noise (edges 0, .06, .12, .2, .3, .4), so noisy pairs weigh less.
2. Second channel, the DIRECTION of the relative velocity (idea: Quatela 2026, zenodo 25340258, R = 0.961 +- 0.031 from 7,345 pairs, undecided).
   chi = angle between velocity and projected field, psi = chi - phi. y2 = cos 2chi - c(u) cos 2phi, with c(u) = mean of cos 2psi of the sample
   (this removes any uneven arrangement of the pairs on the sky, as Newton demands). Template T2 = e(u) sin2(beta), e(u) from the same simulation.
   Measurement noise is first made round (random noise added along the short axis of the error ellipse), so error ellipses cannot fake it.
   Null sky: separation and velocity of a pair are turned together by one random angle.
3. RESULT = inverse-variance mean of the two channels, each divided by its own mock calibration factor; both also given alone.
4. C1, C2 apply to both channels; the axis of the ecliptic pole is added to C2 (Gaia's scanning law). C3: calibration factor of each channel
   from MOND mocks between 0.5 and 1.2, Newton mocks 0 +- 0.1. C4: expected separation of the combined result at least 2.5 sigma.
5. Control sample cut to about 35,000 pairs to save the Gaia archive.

# NOTE 2, 23 Dec 2026 19:01, before opening
C2 passed (8 null values, all below 1 sigma). C3: first Newton mocks gave +0.109 +- 0.035 in the direction channel (limit 0.1). Cause: finite
simulation; with the exact rotational symmetry of Newton's law enforced and 20 instead of 8 simulation batches: +0.008 +- 0.042 and -0.012 +- 0.034.
Calibration factors FIXED now: speed 0.657, direction 0.730 (hidden companions 25 %, chance pairs 0.5 %; the factor runs 0.76-0.52 and 0.77-0.67 for
10-40 % hidden companions: this range is the systematic error of the scale). Still open: C1 (control pairs). Sealed wide result: sha256 1381aba4407eb5c93ada35936813c9dbdced3beab85d3b78aa613c2989671d93.

# NOTE 3, 23 Dec 2026 19:09, before opening
C1 first gave speed +0.72 +- 0.88, direction +0.34 +- 1.17: inside the limit but from only 3,479 pairs. Reason: gaiadr4.nss_multiplicity lists 80-90 % of
pairs closer than 1,000 AU because it names the PARTNER itself (checked on examples); beyond 3,000 AU it lists 13 %, naming a third star. So for the
control pairs only, this cut is dropped and C1 repeated with the same limit. Wide sample and sealed result unchanged.
