# A prediction, frozen on 24 December 2026: the second MIRI visit to TOI-270 d (JWST programme 12157)

The visit had not been made public when this was written. Nothing below may be changed; anyone may do the test.

## What to measure
1. Take the transmission spectrum of the second visit ALONE, from two reductions if there are two, in channels like those of the first visit (26 channels between 5.4 and 11.0 micrometres, errors of about 95 ppm).
2. For each of the three gases that Holmberg et al. (2026) named from the first visit (isobutene, methacrylonitrile, benzonitrile) work out ln B: how much better the spectrum is explained with this gas than with methane, carbon dioxide and water alone. Take the smaller value of the two reductions.
3. S is the highest of the three numbers.

## What must come out (program A of the paper, 20,000 made-up second visits for each case)
| result | if the first visit saw only noise | if one of the three gases is there |
|---|---|---|
| S of 2 or more | 1.3 of 100 (3.1 of 100 if the error bars are a fifth too small) | 31 of 100 |
| S between -0.2 and 2 | 72 of 100 | 64 of 100 |
| S below -0.2 | 27 of 100 | 5 of 100 |
| middle value of S | 0.1 | 1.1 |

Program B of the paper, with other charts for the molecules (1000 made-up visits for each case): S of 2 or more in 1.0 and 37 of 100, S below -0.2 in 49 and 9 of 100.

## How it will be read
- S of 2 or more: noise of the quoted size is rejected for this planet by new light alone. It does not say which gas, and not that it is a gas.
- S below -0.2: speaks against these three gases (not against others, and not against life or ocean in general).
- in between: undecided. This is the most likely outcome in both cases.

"If one of the three gases is there" means: abundance and temperature as the first visit allows them, gases weighted by how well they fit the first visit. With another line of cross sections or another program the numbers move; then the noise must be counted again with that program (programs/A/life_pred3.py shows how).
Not a good test, as our simulation shows: the plain correlation between the spectra of the two visits. It is 0.08 +- 0.19 for noise and 0.15 +- 0.19 for a gas (program A).
