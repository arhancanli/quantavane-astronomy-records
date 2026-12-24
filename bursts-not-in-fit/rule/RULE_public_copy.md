> Public copy. Two short passages in the section on the published model, marked [...], describe details of how the published calculation was rebuilt. They are left out here, and a working title is shortened; they change no cut, test, mark or control. The checksum in RULE.sha256 belongs to the full file, which the author gives on request. Names used below: C25 is Connor et al. 2025; "later" was our word then for "not in the fit"; form C and form E are two ways to put the published model into numbers. What was changed after the rule is told in CHANGES.md.

# RULE (written 24 Dec 2026, 02:02 +0400, before the dispersion of any later burst was compared with any model)
QUESTION. Connor et al. 2025 (Nature Astronomy, arXiv 2409.16952; "C25") printed four numbers from 69 radio bursts: share of the ordinary matter between the galaxies' halos fIGM = 0.76 (+0.10 -0.11), share in halos on the way fX = 0.15 (+0.11 -0.10), host part log-normal with mu = 4.90 (+0.18 -0.20) and sigma = 0.53 (+0.16 -0.14). Partition-free: fd = 0.94 +- 0.05. Do these numbers, held fixed, describe the bursts that were NOT in that fit?
HONEST START. Not blind in the strict sense: dispersions and redshifts are public. Seen before writing: the pairs of the MeerKAT bursts 20220222C, 20220224C, 20230125D, 20230613A, 20230907D, 20231020B (in a table read for host probabilities; several have more dispersion than usual), 20240203C, 20231110A, 20230907D lying near the direction of the Virgo cluster, 20240304B at z = 2.148. No statistic of later bursts was computed. Others fitted old and new bursts together (for example 2506.03536, 2612.27077, 2612.12200); none of the abstracts seen holds the C25 numbers fixed and uses only later bursts.
## Bursts
List: Table 2 of Konietzka et al. (2612.27077, 16 Dec 2026), 161 bursts with redshift, dispersion, place, reference, flags. Not in the fit = absent from C25's Table 1 (20180924B is printed there as 20180924A).
MAIN = not in the fit, host redshift first public after 19 June 2024 (date in the header of the C25 program), and
 spectroscopic redshift; host not chosen with a limit from the dispersion (flag c); host secure: no flag f, and printed probability >= 0.90 where one is printed; not one of the bursts marked with extreme dispersion near the source (mark +; C25 also left such bursts out); 0.0125 < z < 1.5 (the range of the C25 program); Milky Way (NE2001) below 40 percent of the observed dispersion (C25's cut); dispersion below the search limit used by C25 (1,500 for DSA-110, 2,000 for others).
DMex = observed - NE2001 (Python version of the authors, mwprop 2.0.5, 30 kpc) - 30 for the halo (C25's value).
SHOWN APART, no weight: bursts public before 19 June 2024 but absent from the fit; z above 1.5.
## The published model as a frozen hypothesis
Form C = the public program of C25 (GitHub liamconnor/frb_baryon_connor2024) rebuilt step by step [...] and the four printed numbers. Form E = the formulas as printed [...], integrated exactly. The main form is the one whose fit to the 2024 bursts comes closer to the four printed numbers. Done before this rule, on the 2024 bursts only (59): C gives 0.774, 0.141, 4.85, 0.50; E gives 0.812, 0.109, 5.04, 0.48. So C IS MAIN; E is reported beside it.
## Alternatives (fIGM, fX)
A1 gas kept in halos, weak feedback: 0.60, 0.32 (the case C25 themselves reject). A2 a quarter still missing: 0.585, 0.115 (sum 0.70, published proportions). A3 halos emptied, strong feedback: 0.90, 0.05. A4 everything diffuse: 0.835, 0.165 (sum 1.00).
Each alternative gets its own best host numbers from the 2024 bursts alone (so it is not handicapped); nothing is tuned on later bursts. Variation: host numbers fixed at the published ones for all.
## Statistic
T(A) = sum over MAIN of ln p(DMex | z, published) - ln p(DMex | z, A), p normalised from 0 to the search limit.
Absolute test: place of each burst in the published distribution; location = mean of the normal scores times root n (two-sided p), and Kolmogorov-Smirnov p.
The number: total share of the diffuse gas from MAIN alone, 0.91 x s, where s scales both published shares together and the host mu and sigma are free (flat priors of C25); beside it the free fit of all four numbers and C25's partition-free fd (its equations 4 to 6), each from MAIN alone.
## Verdict
SUPPORTS: T(A1) and T(A2) both above ln 10 = 2.3, location p and KS p both above 0.01.
SUPPORTS THE SHARE, NOT THE WHOLE MODEL: T(A1) and T(A2) above 2.3, but location or KS p below 0.01.
AGAINST: T(A1) or T(A2) below -2.3.
Otherwise CANNOT TELL. T(A3) and T(A4) are reported with the same limits, apart: C25's own errors contain both.
## Effects of choice
1 Bursts with much dispersion are smeared inside a frequency channel and found less often: weight (effective width / width at zero)^(-0.6) by telescope (1 ms bursts, counts falling as fluence^-1.2). 2 Faint distant hosts are lost: the host part of those kept is larger, mu + 0.5 sigma^2 x min(z/0.5, 1). 3 Milky Way errors: 10 percent of NE2001 and 15 for the halo. 4 Host part growing with redshift, (1+z)^1.08 (2612.27077). Each is put into artificial samples; 1 is also put into the likelihood as a variation.
## Controls that must come out right
K1 2024 bursts give the four printed numbers back, each within half the printed error (seen above: yes for C).
K2 C25's equations 4 to 6 on the 2024 bursts give fd 0.94 within 0.03 (done: 0.926).
K3 my NE2001 against the 69 printed values: median difference below 1, at least 90 percent within 3.
K4 200 artificial samples per world at the redshifts of MAIN: under the published truth T false alarms (T < -2.3) below 10 percent; the share comes back within 0.03 and lies inside its 68 percent range in 58 to 78 percent of samples, without choice effects. With them: bias reported.
If K1 or K4 fails, no verdict.
## Variations, reported all
V1 form E; V2 host numbers fixed; V3 NE2025 for NE2001; V4 halo 10 and 50; V5 latitude above 10 degrees; V6 z above 0.1 and above 0.2; V7 only first public after 25 Sept 2024 (posting of C25); V8 with the marked bursts (+); V9 with the detection weight; V10 each burst left out in turn; V11 by telescope; V12 without sight lines that pass within R500 of a cluster (MCXC-II, PSZ2) nearer than the burst.
The number published is T with the share beside it. A second program (Monte Carlo draws, another language) must agree within 0.5 in T and 0.02 in the share.
