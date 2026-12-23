# The damping time of the main ringdown tone in nine new black hole mergers

When two black holes merge, the new black hole rings like a struck bell and falls silent. Einstein's theory says how fast the main tone must fade once the mass and the spin of the black hole are known. The LIGO, Virgo and KAGRA collaboration (LVK) found in 31 earlier events that the tone seems to fade slightly too slowly (by 7 per cent, with an error of 5 to 6 per cent). Here the same thing is measured in nine mergers whose data were released on 16 December 2026.

**Result.** Taken together the nine give a change of the damping time of +0.03 +- 0.11 (one standard deviation). A second program, written separately, gives +0.09 +- 0.10; in the form fixed beforehand, which turned out to be unstable, it gave +0.19 +- 0.10. All three numbers are corrected for a lean of the method itself, which was measured with simulated signals. This agrees with relativity, and it also agrees with the small excess that the LVK reported. The nine events are too few and too quiet to decide.

**What it is not.** It is not a sign of new physics and not a new confirmation of relativity. The LVK has announced its own, better analysis of all events of this part of the run; it should replace this note.

**Main doubts.** Two of the nine events pull strongly in opposite directions and nearly cancel. The LVK reports for exactly these two that the measured spins depend somewhat on the waveform that is used, and our waveforms do not contain the wobble (precession) of the orbit. The way in which the second program combines its samples was changed after the events had been opened, and this lowered its value; the paper gives both. A third method, which looks only at the fading tone, gives a high value from one start time, but it is not stable.

Preprint, not peer reviewed. Nobody outside has checked it yet.

## Files
- `paper.pdf`, source in `tex/`
- `data/events.csv`: the nine events with the values of both programs and of the damped tone alone (5, 50 and 95 per cent points)
- `data/joint.csv`: the nine together in every version: raw value, lean, error of the lean, scatter, corrected value, number of simulated signals, how often the raw interval contains the truth. Use the corrected values only
- `data/selection.csv`: the 19 candidates and the loudness below and above the last stable orbit
- `data/numbers.json`: all numbers; `data/typed_numbers.csv`: the numbers typed by hand in the paper and where they come from
- `data/first_program_events.npz`: samples of the nine events and of 14 earlier control events. Columns: chirp mass and mass ratio (detector frame), two aligned spins, change of frequency, change of damping time. `NAME_fill`: run with filled tails, columns change of frequency, change of damping time, weight
- `data/first_program_injections.npz`: the simulated signals. `gr_EVENT_k` relativity, loudness of the catalogue; `grm_` relativity, loudness of our fit; `t3_` damping time changed by +0.3; `grc_` like twelve earlier events; `zx_`, `ze_` pairs with our waveform and with SEOBNRv4PHM, no noise. The last two columns are always the changes of frequency and damping time
- `data/second_program_events.npz`, `second_program_injections.npz`: `_A` log likelihood of the damped tone alone for start times 7, 10 and 13 M on a grid (41 frequency changes from -0.4 to 0.4, 57 damping time changes from -0.8 to 2); `_B` samples of the whole-signal fit; `_Bfill` the same with filled tails and weights; `_snr` loudness in the two detectors; `_onlyH1`, `_onlyL1` one detector; `_onlyE` with SEOBNRv4; `near_` events that just miss the selection
- `data/lvk_public_quantiles.csv`: 5, 16, 50, 84 and 95 per cent points of the 33 public LVK posteriors (doi 10.5281/zenodo.21454847, CC BY 4.0), with a prior flat in the damping time and flat in the damping rate
- `data/pseudo.npz`: joint values of the simulated catalogues, for Figure 2
- `rule_first_program.md`, `rule_second_program.md`: the rules as they were written before the nine events were opened, unchanged (in the second one, "lane" means the first program)

## Quick check
`python code/joint.py` (numpy, scipy; about two minutes) computes all joint values from the samples. `python code/make_numbers.py` writes the tables and the numbers of the paper, `python code/figures.py` the figures, and `python code/check_paper.py` compares every number in the text with the files.

## Full run
Copy `code/first` to `WORK/code` and `code/second` to `WORK/second/code`; data are kept in `WORK/data` and `WORK/second/data`.
- First program: `events.py` and `loud.py` (catalogue), `select_events.py` (rule), `osdf.py` (strain), `onsource.py` (events), `inject.py` (simulated signals), `syst.py` (other waveform), `score.py` (tests and the first joint value, from 1200 samples per event), `fill_tails.py`. It needs jax, ripplegw 0.5.1, lalsimulation and h5py.
- Second program: `table.py` (waveform tables and tones), `run.py on` and `run.py inj` (events, simulated signals), `score.py` (controls, frozen form of the joint value), `tails.py` and `tails_injections.py` (filled tails), `diag.py` (single detectors), `verify.py` (compares the strain with a fresh reading).

## Sources
Strain and catalogue: Gravitational Wave Open Science Center (gwosc.org), a service of the LIGO Scientific Collaboration, the Virgo Collaboration and KAGRA. Earlier posteriors: LVK data release for GWTC-5.0 (doi 10.5281/zenodo.21454847). The full acknowledgement is in the paper. Licence of our text, tables and code: CC BY 4.0. The work was done with the help of an AI system, as stated in the paper.
