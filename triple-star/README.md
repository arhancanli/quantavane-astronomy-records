# TIC 421256472: a compact triple star, with predicted eclipses

Preprint: [note/note.pdf](note/note.pdf), published as [doi:10.5281/zenodo.25568330](https://doi.org/10.5281/zenodo.25568330) on 23 December 2026. Version 2 (24 December 2026) adds a check with older data of other telescopes. Gaia DR4 5772491919057111424, magnitude 12.9, RA 216.8415, Dec -82.4988.

| Date | Deepest point (UTC) | Start and end | Depth |
|---|---|---|---|
| **8 January 2027** | 06:25 +- 27 min | 02:50 to 10:30 | 2.6 % (2 to 4 %) |
| **27 March 2027** | 04:28 +- 25 min | 26 Mar 20:05 to 27 Mar 09:55 | 2.9 % (2.6 to 3.1 %) |

Observers in Chile can see both deepest points; a 30 to 40 cm telescope with a red filter is enough. An ordinary eclipse of the inner pair ends on 8 January at 00:26 UTC: do not mistake it for the event. Observations of either date are very welcome, also if nothing happens.

## Confirmed by a second telescope (version 2)
The ASAS-SN survey was not used for the model. Its old images cover 14 passages of the third star between February 2015 and December 2025; TESS saw only one of them. **The star is fainter at the published times by 0.91 +- 0.15 of the published depth, 6.2 standard errors (5.6 with the real noise); none of 243 wrong clocks does as well.** These data also support the hour of 8 January: 06:20 UTC +- 50 minutes, where the model says 06:25. The dates, their errors and the depths above are unchanged. The data cannot find the 77.6 days without help, so this is a test of the prediction and not a second discovery.

`check_2015_2025/`: this check. `python check_2015_2025/check.py` repeats the number from the table in one second. `data/asassn_visits.csv`: every ASAS-SN visit with the ordinary eclipse and the third star as the model has them; `data/neowise_exposures.csv`: NEOWISE; `programs/` and `first_program/`: the two programs (they read the light curve that `first_program/fetch.py` gets from the ASAS-SN Sky Patrol); `RULE_ASASSN.md` and `RULE_NEOWISE.md`: the rules written before the brightness was opened; `logs/`.

`code/`: programs of the main analysis; `note/tilt.py` and `note/fig2.py`: the predictions; `data/`: measured times, Gaia values, samples of the model.
