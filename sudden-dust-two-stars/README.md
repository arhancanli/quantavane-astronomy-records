# Sudden warm dust at two quiet stars

Preprint, not peer reviewed: [paper.pdf](paper.pdf). Arhan Canli, Quantavane, Dubai. Version 2, 23 December 2026.

**Changes against version 1:** version 1 said that all exposures are free of artefact marks. That was wrong: 63 of the 391 exposures of TYC 3137-2851-1 carry a mark for a possible glint. They agree with the clean ones, and the rise is the same without them (`data/artefact_marks.csv`). The distances are 1057 and 661 parsecs, not 1133 and 685 (Gaia's parallax correction had not been applied). The events and the dust are unchanged.

**What was found.** Two stars that had been quiet for years began to shine in the infrared within a few months.
- **Gaia DR4 5524663853586024832**, a star like the Sun, magnitude 15.1, RA 133.72105, Dec -41.44296. In 2018 its light at 4.6 micrometres rose 2.3 times and its visible light by 7 per cent. Part of the extra infrared light was still there in 2024.
- **TYC 3137-2851-1** (Gaia DR4 2072252760335820928), an F star, magnitude 12.6, RA 299.58164, Dec 37.85276. Between May 2017 and May 2018 it brightened by about 60 per cent at 4.6 micrometres, later by 3 per cent in visible light.

**What we think it is.** Warm dust set free near the star.
**Not proven:** that bodies collided. A broken asteroid of about 70 or 110 km would be enough dust; planets are not needed. The first star could be young or active, the second could have a companion that we do not see. Its visible light did not follow the dust, and we cannot explain that yet.
**Needed now:** a spectrum of each star (lithium at 6708 A, H alpha) and a sharp infrared picture of the second one. Table 2 of the paper says which observation would decide what.
**Not ours:** similar stars were found before by others; the paper names them. A third star on our list, J063105.72+353728.5, was published by Ludvig Flink on the same day and is not our find.

## Files
- `paper.pdf`, `paper/`: the paper, its source and figures.
- `data/`: all light curves and results as CSV. `data/COLUMNS.md` describes every column.
- `code/first_program/`: search, rule, false alarms, place of the new light. `code/second_program/`: the separate program that got 42 numbered positions, and its check of both stars. `code/visible_and_later/`: ASAS-SN, SPHEREx, TESS, Gaia alerts and the search in other authors' files. The programs are given as they were run, with local paths shortened; they need the raw data, which are public at ESA, at IRSA and at the ASAS-SN Sky Patrol.
- `code/check_paper.py`: compares the numbers in the text with the files. Run `python3 check_paper.py ../paper/paper.tex`.
- `code/first_program/artefact_marks.py`: marked against clean exposures (new in version 2).
- `code/make_data.py`, `code/make_figures.py`: tables and figures.

The programs, figures and texts were made with the help of Claude (Anthropic), an AI system, under the author's direction. Both programs come from the same system, so they are separate but not fully independent.
Errors and earlier publications of these stars: please write to arhan@quantavane.com.
Licence: CC BY 4.0.
