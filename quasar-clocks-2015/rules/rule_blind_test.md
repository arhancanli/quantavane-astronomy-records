# Rule of the check program and its blind test

*Written for this release from the program and its record.* The check program had no separate rule file: what was fixed beforehand is the program itself, `programs/check2/ref3_blind.py`, written at 00:32 on 24 December 2026 (UTC+4) and opened once at 00:33.

1. Candidates with at least 20 averages of 15 days are put in the order of the SHA-256 hash of `referee-24dec-` plus their label; the same for the ordinary quasars. The first 40 of each are the blind sample. All others are scored in the same run.
2. For each quasar the old points give a forecast (frequency, phase, size with errors). It is scored eight times: once as it is and seven times with the old points shifted by a random part of the period. The place of the true one is random.
3. For each version: the natural logarithm of p(new data | old data, sine wave and flicker) / p(new data | old data, flicker), and the numbers for the slope of the later light change on the forecast.
4. All scores go to `results/blind/scores_sealed.json`, the places of the true versions to `results/blind/key_sealed.json`. Their SHA-256 hashes were written down before the key was used: edb1661f8d1af5f98fc826b4f7731df58e6992f9d4f5220fb422ef401b6113a4 (scores) and a03cb4d20aec9db2e8d0899f7b9b14d62423f47ae531b7c118e7ba1ea29c3b52 (key).
5. Answer: the weighted mean slope at the true phases against 4,000 sets of false phases; error by drawing the quasars again.

Known weak points: the true score of one quasar (PG 1302-102) had been seen before, in a test of the code. The hashes were not published beforehand. The result of the first program was known when the check was made. The made-up classes (`ref4_sim.py`), the limits and the numbers for the years after 2020 were computed after the opening.
