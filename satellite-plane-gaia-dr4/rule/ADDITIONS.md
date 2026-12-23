# Additions to the sealed rule
The text of RULE_sealed.md was closed on 23 December 2026 at 23:59 (Dubai time) and has not been changed; its SHA-256 is in RULE_sealed.sha256 (check with: shasum -a 256 -c RULE_sealed.sha256). In it "rival deposit" means the work of another author on the same question (Bayraktar 2026), which is cited in the paper.

## Written during the first run
24 Dec 00:21: written after the verdict of set P (UNDECIDED, M = +0.67 / +0.80 in the two programs) and before any own motion was compared with M. Own motion accepted if 2 x gain in ln L over 'no galaxy' is above 25, at least 4 stars with membership above 0.5, and the second-best solution is worse by more than 4 in ln L; where the own DR3 fails and the own DR4 passes, the published DR3 value is used in set O. Reddening: mean of the DR4 extinction map over 16 pixels of 7 arcmin (ICRS index; the Galactic index gives nonsense at the south pole, tested). Fields come in the order of 'most room to move', the archive needs about a minute a query.
Added question (not planned): the limit on f of the faint satellites at the shape of the classical plane (code/satplane_limit.py), because the first look showed f small.

## Repairs of 24 December 2026, after the first result was known
1. The program did not follow the rule: Bootes V, Draco III, Bootes VI and Leo Minor I have a motion adopted by the Local Volume Database, but the program did not find it and left them out. They are back. The rule is unchanged. The verdict of question (b) changed from undecided to towards.
2. DELVE 2 is moved to the family of the Large Magellanic Cloud in the main sample (Vasiliev 2024, Cerny 2026). The test (b) keeps the list of the rule; both numbers are given.
3. Chance values now come from simulations of the same number that is counted (a sum of parts of poles), with the errors of the motions.
4. New galaxies (Hercules II, Pegasus VIII, Virgo IV), announced after the rule, are shown apart.
