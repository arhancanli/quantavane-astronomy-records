# neardots: RULE, frozen 24 Dec 2026 before any of the 456 spectra was opened
Question: are there near little red dots (redshift 0.04 to 0.42) among the 456 objects that Gaia DR4's quasar program puts at redshift 4.6 to 6.3 (list qsoc_highz.csv, made by the lane lrd from table numbers only: G < 20.2, 0.9 < BP-RP < 2.4, |b| > 8 degrees)?
Already seen before this file: spectra of 5 known dots, 9 dots of the public register SkyDex, 16 objects SIMBAD calls far quasars, 10 green peas, 8 ordinary Seyfert 1 galaxies, 5 emission galaxies, 8 red quasars, 6 M stars, 6 carbon stars, 8 cataclysmic variables, 4 symbiotic stars, 4 planetary nebulae (controls_measured.json). Three known dots (J1025+1402, J1022+0841, J1717+3807) and some far quasars are members of the 456: they are controls, not finds.
## Forecast (made before)
Printed: 3 dots in SDSS over 9,376 square degrees with G < 20 (5 in SDSS+DESI). Sky searched 35,500 square degrees. If SDSS had missed none: 11 dots brighter than G 20.2, 8 of them not in SDSS. This road gives back 3 of 4 (J1047 is lost, J0302 is not in the list), and Poisson from 3 objects is wide: expected new ones 4 to 6, range 1 to 18. If none: density under a third of the printed lower bound for these colours.
## Step 0, table: compact
ext = G - RP - (0.02 + 0.60 (BP-RP)) <= 0.45 (known dots: -0.14, -0.05, 0.29). The others are extended or blended light and are NOT opened in this round (download limit).
## Step A, RP spectrum (measure.py, 'value_added' calibration, 640-960 nm)
lam = place of the strongest line in 680-930 nm; ew = its equivalent width as observed in nm; snr = height over the ripple beside it; brk = continuum on the blue side / red side.
- LINE: snr >= 5 and ew >= 22 (known dots 11.8-23.9 and 33-186).
- STEP: LINE and brk < 0.45: far quasar type (known far quasars 0.19-0.37). BP is read only for a random tenth.
- PASS: LINE and brk >= 0.55 or not measurable; GREY 0.45-0.55: both go to step B.
- WEAK: 3 <= snr < 5 or 10 <= ew < 22, with brk >= 0.55 and snr >= 3 and ew >= 10: only listed. Rest: NONE.
## Step B, BP spectrum (400-650 nm)
blue = continuum at 0.60-0.715 lam / continuum beside the line; uv = light at 404-470 nm / the same; ratio = (H-beta + [O III]) / H-alpha.
- FAR: blue < 0.25 (known far quasars <= 0.05, dots >= 0.44).
- BLUE: blue > 1.30 or uv > 1.40 or ratio > 1.20 (green peas and blue Seyferts): not a dot by this rule.
- STRONG CANDIDATE: 0.25 <= blue <= 1.30, uv <= 1.40, 0.10 <= ratio <= 1.20 and the second line stands in its place (o3s >= 3 and |off| <= 8 nm). All five known dots pass, none of the 74 other controls may pass.
- CANDIDATE: blue and uv as above, second line weak or not readable (lam above 830 nm).
## Step C, by eye, blind
All PASS and GREY objects, 20 random others of the list and 30 controls, under random numbers, no names, no places: verdict dot / far quasar / blue emission galaxy / star or nothing. At least 80 % of the controls must come out right, otherwise the look is not used. A STRONG CANDIDATE needs the verdict dot; a CANDIDATE one that is seen as something else is dropped to OTHER.
## Step D, second program
Written apart, 'basic' calibration, fit of whole model spectra (dot: H-alpha, H-beta, [O III] at one redshift on a broken power law; far quasar: power law with a step at the line). The dot model must win and the redshift agree within 0.01.
## Step E, look-up (only after A to D)
SIMBAD, Milliquas, VizieR (2MASS, WISE, PS1, SkyMapper, DELVE, GALEX, X-ray, radio), DESI DR1, public spectra. Known with a printed redshift: named so. Colours that speak for a dot: V shape (blue in the ultraviolet, red in the optical), W1-W2 0.3 to 1.4, no strong radio, X-ray faint. Colours that speak against: parallax or motion above 5 sigma, infrared of a star (W1-W2 near 0 with J-K 0.7-1).
Words: nothing is called a dot before a sharp spectrum shows broad H-alpha. "Dot candidate" means: a near object with a very strong H-alpha line, red or flat continuum, compact.
## What counts as success
At least one STRONG CANDIDATE not in print. A public sharp spectrum with broad H-alpha: CONFIRMED.

## Addendum, 24 Dec 2026, still before any of the 456 spectra was looked at (download running, nothing printed but counts)
Second program (second.py) tried on the same controls: known dots win over the far-quasar model by 14.5 to 29.1 and over "no line" by 17.1 to 29.9 units; true far quasars -1.8 to 5.4 over the far model. Marks: dot model wins if dot_far >= 8 and dot_none >= 10 and |z(second) - z(first)| <= 0.010.

## Addendum 2, 24 Dec 2026, after steps A to D, before any catalogue was asked about the survivors
Finding of A to D that the rule did not foresee: not a handful but about 130 of 341 objects show a strong H-alpha line on a red or flat continuum. Two reasons a common Seyfert can look so: dust of the Milky Way (half of them lie within 23 degrees of its plane) and dust in the object itself. Steps A to D therefore prove "near object with strong H-alpha", not "dot". Ranks after the look-up:
- blue0 = the number blue corrected for Milky Way dust (E(B-V) of Schlegel et al. as printed in the Legacy, NOIRLab or SkyMapper tables; k = 2.74 (550/lam)^1.4). opt = log of f_lam at 920 nm over 480 nm, dust corrected. uvx = log of f_lam at 227 nm (GALEX) over 480 nm, dust corrected. Known dots: opt -0.16 to 0.48, uvx 0.08 to 0.66 (J0302: -0.17). 150 infrared-red Seyferts from SIMBAD: opt -0.33 to 0.11, uvx -0.53 to 0.62 (medians -0.07 and 0.07).
- RANK 1: rest equivalent width of H-alpha >= 900 A (three of the five known dots 1197-1515; all controls that are ordinary Seyferts <= 752), blue0 <= 1.15, compact in ground pictures (PSF, or no picture), no bright X-ray source (eROSITA or ROSAT within 15"/30") and no parallax or motion above 5 sigma.
- RANK 2: 350 <= rest width < 900, blue0 <= 0.80 or opt >= 0.05, uvx >= 0 (measured), compact, no bright X-ray source.
- RED AGN: every other survivor. These are near red broad-line objects, probably dust-reddened Seyferts; not called dots.
The ultraviolet light cannot separate alone: a third of the common red Seyferts also pass uvx >= 0. So rank 2 is a list for telescopes, not a find.
