# Do nine new black hole mergers together obey Hawking's area law?

When two black holes merge, the surface of the new black hole should never be smaller than the surfaces of the two old ones together. This is Hawking's area law. Here it is tested with nine mergers whose data were released on 16 December 2026, taken together.

**Result: undecided.** The area is larger after the merger by 63 per cent (90 per cent range 23 to 104). A second, separately written program gives 73 per cent (30 to 115). Relativity expects about 50. But this does not settle the question: about one in twenty simulated groups of nine mergers whose area does not grow, and whose final black hole does not spin, looks as good as the real data. That is 1.6 to 1.7 sigma. For "supported" our rule asked for 2.

**What it is not.** It is not a confirmation of the law, not a violation, and not a criticism of published tests. The 4.4 sigma of the LIGO, Virgo and KAGRA collaborations (LVK) for the very loud merger GW250114 are defined in another way than our numbers, and our simulations support their conclusion.

**The rule was changed on the way.** It was written before the nine events were opened. In its original form it did not allow the opening, because two of its six controls had failed, and it would have given 0.24 sigma, also undecided. Three amendments followed, all before the opening. All versions are in `rule/`, unchanged, with checksums and times from our own computer. We were not blind to the frequencies and damping times of the nine: our earlier note (doi 10.5281/zenodo.25578263) contains them.

**Main doubts.** The area before and the final spin depend on priors; the waveforms contain no precession; one common growth and one common final spin are assumed for all nine; the start of the ring matters. The endings without growth are inventions that test the method, not nature.

**What would decide.** Rings with a total loudness of about 25, against 15 here: one merger a little louder than GW250114, or about 25 like ours.

Preprint, not peer reviewed. Nobody outside has checked it yet.

## Files
- `paper.pdf`, source in `tex/`
- `data/events.csv`: areas before, loudness and growth for the nine events; six more rows (four near misses of the selection and two controls) from the first program only. y is ln(area after / area before); the change is exp(y) - 1. Areas are in units of 16 pi (G Msun / c^2)^2, detector frame
- `data/calibration.csv`: the calibration. Endings: G relativity; N0, N3, N7 no growth with final spin 0, 0.28, 0.69; `t` same height at the peak as the relativity signal, `m` ring as loud as measured. 400 signals per event, 6000 groups of nine
- `data/gw150914.csv`: GW150914 step by step; `data/published_settings.csv`: simulated signals analysed with the published settings for GW250114 and GW150914; `data/forecast.csv`; `data/starts.csv`: noiseless signals, what one tone leaves over at each start time
- `data/first_program.npz`, `data/second_program.npz`: ln likelihoods on the plane of y and final spin for every event and setting, and the first program's simulated signals. The names are explained at the top of `code/joint.py`
- `data/results.json` (made by `joint.py`), `data/runs.json` (results of the finished runs of the second program), `data/logs/`: what these runs printed; `data/typed_numbers.csv`: the numbers typed by hand in the paper and where they come from
- `rule/`: the rule, its three amendments, the expected power written before the opening, checksums. In the rule "ringdown" means our earlier note

## Quick check (numpy, scipy, matplotlib; Python 3.12 or later; under a minute)
`python code/check_paper.py` computes the joint values again from the likelihoods and compares every number of the text with the files. `python code/joint.py`, `python code/make_numbers.py` and `python code/figures.py` make the results, tables and figures again.

## Full run
The strain is not included. It is public at gwosc.org; the earlier note contains the program that fetches it.
- First program, `code/first`: `controls.py` (GW250114, GW150914), `sims.py` (simulated signals), `score.py marks` (controls of the rule), `openrun.py` and `openscore.py` (the nine events), `theory.py`, `whole_wave.py` (the second reading named in the rule). `core.py` is the second program of the earlier note. The folder of that note is given in `AREA_RINGDOWN` and `AREA_EARLIER`.
- Second program, `code/second`: `waveforms.py`, `before.py` (relativity fit and area before), `cal.py data` (rings of the nine), `calibrate.py 10 400` (main calibration, log in `data/logs/calibrate.log`), `cal.py sim 10 800` and `pure_tones.py`, `gw150914.py`, `published.py`, `gw250114_x.py`, `shuffle.py`, `starts.py`, `forecast.py`. Folders: `AREA_STRAIN` (strain), `AREA_FIRST` (fits of the first program), `AREA_WORK` (results). It needs lalsimulation for `waveforms.py`. `forecast.py` was planned for eight loudness steps; the paper uses the two that were finished (8 and 12).

## Sources
Strain and catalogue: Gravitational Wave Open Science Center (gwosc.org), a service of the LIGO Scientific Collaboration, the Virgo Collaboration and KAGRA. The full acknowledgement is in the paper. Licence of our text, tables and code: CC BY 4.0. The work was done with the help of an AI system, as stated in the paper.
