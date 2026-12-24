# No echo from a warm surface just outside black holes: limits from 10^-48 m to one metre, with 42 mergers

If the horizon of a black hole were replaced by a surface that reflects like a warm body, the merger of two black holes would be followed by an echo. The delay of the echo tells how far from the horizon the surface lies. We look for the first echo in the public data of 42 mergers (2015 to November 2025), for every distance from 10^-48 m to one metre, the same in all mergers.

**What is seen.** No echo at any of these distances.

**The limits (90 per cent, CLs; 1 = full echo).** Surface one Planck length from the horizon: **about 0.1 for either sign** of the phase of the reflection (main program 0.07 and 0.11, or 0.08 and 0.11 with 60 000 artificial catalogues instead of 4000; third program 0.09 and 0.11; noise alone would give 0.10). Over the 26 powers of ten around it: nowhere weaker than 0.16. With the distance free in each event: 0.14 for both signs, where an earlier study of 47 events had 0.4 (arXiv:2301.00025). With the delay as free as in the latest search at the Planck length: 0.13 and 0.15, where that search has 0.183 and 0.187 (doi:10.5281/zenodo.25396992).

**What it does not mean.** It is no proof of horizons. "Full" assumes that the whole observed wave started inside the barrier around the black hole; if only the wave after the peak did, the limits weaken by a factor of 1.5, and of 3.1 for the wave from 10 GM/c^3 after the peak. An echo made only by waves that fall in from outside is much weaker and is not excluded. If the growing horizon swallows most of the echo (arXiv:2611.41157), this search says nothing.

**GW190521.** This merger (GW190521_030229) is the one for which such an echo has been claimed (arXiv:2201.00047; Bayes factor 8, and 9.2 in arXiv:2301.00025; first echo about 1.07 of the full size). It is not among our events, because neither of the two lists from which we took them contains it, and we have not tested it alone. Our limit says only that an echo of that relative size is not common to all mergers.

**Not blind.** The first rule was frozen before one distance, the Planck length, was looked at; its simple recipe gave 0.030, a gift of the noise, and was replaced by CLs afterwards. The rule for all distances was frozen before our map was computed, but after an exploratory map by the hostile check had been seen.

Preprint, not peer reviewed. Nobody outside has checked the programs.

## Files
- `paper.pdf`, source in `tex/`
- `data/limits.csv`: **the table for theorists.** One line per distance (log10 in Planck lengths, and metres). For each of four cases the 90 per cent CLs limit, the 16, 50 and 84 per cent points of the limits that noise alone would give, and the chance of noise for what is seen. inside_plus, inside_minus: warm surface, the whole wave starts inside the barrier, both signs of the phase. outside_plus: warm surface, the wave comes from outside (in units of its own, much smaller, prediction). flat: the same fraction reflected at all frequencies
- `data/events.csv`: the 42 events with final mass and spin (medians and 90 per cent ranges of the LVK samples), echo time for one Planck length, loudness (signal-to-noise ratio) of a full echo, chance of noise for both signs
- `data/result.json`: all results of the first program; `data/catalogues.csv`: the sums of 4000 artificial catalogues for six headline limits; `data/prog2_on.json`, `prog2_off.json`: second program, events and noise; `data/referee_limits.json`: third program
- `data/event_values/`: what the first program found for each merger; `data/posterior/`: about 2100 rows of the LVK samples per event (final mass, final spin, masses, effective spin; Zenodo records in each file; CC BY 4.0); `data/sources.json`: their addresses; `data/ev.json`: catalogue values from gwosc.org; `data/kerr_R2.npz`: reflection of the barrier; `data/older_search_events.csv`: events of doi:10.5281/zenodo.25396992; `data/typed_numbers.csv`: the numbers typed by hand in the paper; `data/reader2_stat.json`: headline limits with 60 000 artificial catalogues, by the second reader
- `rule/`: the two frozen rules and the amendment that repeated two kinds of tests with more simulations before the events were opened. The heading of the amendment says 12:3x; it was frozen at 12:28 (`checksums_map.txt`). The first run of the tests, with its two misses, is `logs/map/marks.log`, the second `marks_again.log`. `checksums_first_opening.txt` and `checksums_map.txt` are the lists made at that time on our own computer; paths in the programs were shortened later, so the programs here have other checksums. `checksums.txt`: the rules as they are here
- `logs/`: what each program printed. `logs/first_opening/`: the first look at one distance, including the 0.030 and a spin of GW241127 that was wrong (0.46, now 0.59); it is superseded and kept as it was
- `code/first/`: first program; `code/second/`: second program; `code/referee/`: third program, written for a hostile check; `code/first_opening/`: the programs of the first look; `code/reader2/`, `logs/reader2/`: checks by a second reader (own statistics from the stored sums, own filter for GW250114). All were written with the same AI system, so they are separate but not independent

## Quick check (plain Python 3, nothing else; seconds)
`python code/check_paper.py` computes six limits again from the artificial catalogues, compares the table with the results and every number of the paper with the files. `python code/make_numbers.py` makes the numbers of the text again.

## Full run (numpy, scipy, h5py, certifi, matplotlib, lalsuite; about an hour of computing)
1. `cd` to this folder. `mkdir -p map/post data/strain`. `python code/first/strain_fetch.py $(cat data/strain_list.txt)` reads the strain (about 1.3 GB) through OSDF, the access that gwosc.org names. `cp data/posterior/*.npz map/post/` (or `python code/first/echo_post_fetch.py data/sources.json map/post`, slowly, from Zenodo)
2. `python code/first/kerr_gamma.py data/kerr_R2.npz` (barrier), `python code/first/echo_map.py run`, `echo_map.py sim 8 EVENTS`, `SIMECHO=1 echo_map.py sim 10 EVENTS` and `SIMECHO=1 SIMSTART=10 echo_map.py sim 30 EVENTS` (the eight loudest: GW250114_082203 GW240920_124024 GW230814_230901 GW250207_115645 GW231226_101520 GW241127_061008 GW240621_195059 GW240615_113620), `echo_map_sum.py marks`, `echo_map_more.py` (the marks again, amendment 1), `echo_phase_check.py`, `echo_ten_count.py`, `echo_map_sum.py open`, `echo_map_out.py`
3. `python code/second/echo_map2.py off` and `on`
4. Third program: `ref_barrier.py`, `ref_echo.py all`, `ref_lim.py mine gauss`, `ref_lim.py mine flat15`, `ref_2016.py`

## Sources
Strain and catalogue: Gravitational Wave Open Science Center (gwosc.org), a service of the LIGO Scientific Collaboration, the Virgo Collaboration and KAGRA. Posterior samples: Zenodo records 6513631, 8177023, 17014085, 20348005, 20348006, 24406113 (CC BY 4.0). Licence of our text, tables and programs: CC BY 4.0. The work was done with the help of an AI system, as stated in the paper.
