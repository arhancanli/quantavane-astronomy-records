# Rule of the referee, frozen 24 Dec 2026 before any of the 399 stars went through the referee's program (time and hash in out/rule.sha; seed in out/seed.txt written before)
Seen before: all files of full2, own recount, results of my program on the FIRST paper's lists (189 curves, out/tune.jsonl), none of the 399.
## Own program (code/refgp.py)
Light curves second/lc (all sectors kept by the lane, up to six), 1 to 3 hour bins. Noise = white + slowly varying covariance, size chosen by likelihood in each trial alike. Tide with the angle of Gaia's orbit held fixed, two numbers (a>0, 0<=sin2i<=1). D = gain in 2 ln L over beaming alone. Nulls inside each star: all other phases, 20 wrong periods with the same search.
YES = in one of the two fluxes: D >= 12, D >= 1.5 x the largest null, D >= 0.7 x the gain with a free angle, free angle within max(35 deg, 3 errors) of Gaia, 2 or more passages, and at least 60 % of the sectors with an amplitude above 1 error. NO = best flux has D < 6 or D below the 95 % point of the other phases. Else UNCLEAR.
False pass = the same program on 399 curves with their own orbit moved by 0.25 to 0.75 of a period and on 399 curves with the orbit of another PASS star.
## Blind look
Panels without a model (one straight line off each stretch, one colour a passage, black = median), folded at the place my program found, only a number on each: all A, B, pending, 20 C, 60 shifted, 60 scrambled. y = same shape comes back near phase 0 in most passages, m = cannot say, n = no. Marks hashed before the key. Mark to pass: at most 6 of 120 nulls called y. The sample asked for (40 A, 20 C, 40 nulls) is drawn first with the seed and is part of it.
## Fakes (differences of 9 or more count, 2 ln L)
heat: companion's light and heat, r^-2 (1 + k sin(nu+w)), positive, |k|<=1, against the tide, same number of free numbers. waves at P and P/2 (4 numbers). Half or double period. Spots at the pseudo-synchronous period (7 % range). Eclipses: all points within the largest possible eclipse time of the two conjunctions of Gaia's orbit are cut; the pulse "stands without them" if D >= 9 and above the largest other phase.
## Final class A
Frozen class rule of version 3 of the published paper (second program must say yes; clear in a picture without a model; position good; not ruled by eclipses), and not contradicted by my program (NO, or other phase clearly better).
