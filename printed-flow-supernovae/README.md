# The bulk flow printed from CosmicFlows-4, tested on 867 supernovae outside that catalogue

Author: Arhan Canli, Quantavane, Dubai (arhan@quantavane.com). 24 December 2026. Preprint, not peer reviewed. Licence: CC BY 4.0 (paper, tables), MIT (programs).

**The question.** Watkins et al. (2023) found from the distance catalogue CosmicFlows-4 that everything within 200 Mpc/h of us moves together at 419 +- 36 km/s, much faster than the standard model of cosmology expects. Do supernovae show the same flow if their distances are not in that catalogue? The printed speed and direction are held fixed; nothing of them is fitted again.

**The answer.** 867 supernovae give 373 +- 103 km/s along the printed direction. An ordinary universe does this in 0.2 percent of artificial skies. But a map of the galaxies around us, with its published external flow, already predicts 151 km/s; once that is allowed for, it is 1 to 2.5 percent.

**The doubts.** Most of the signal comes from the second release of the ZTF survey. Its authors write that its photometric accuracy "is not yet suited for cosmological parameter inference". An error of its brightness scale that changes with declination would look like this flow, and we cannot exclude it. The 117 supernovae without any ZTF photometry give 295 +- 212 km/s, which confirms nothing by itself. With 318 more ZTF supernovae whose redshift does not come from the host galaxy (1185 in all) the speed is 300 +- 96 km/s. Supernovae that are inside CosmicFlows-4 give 261 +- 83.

**What is not new.** Bulk flows from supernovae have been measured many times, also with the Hawaii sample (Do et al. 2026) and with about 850 early ZTF supernovae (Brinnel 2024, known to us from the abstract only). The external flow of the galaxy map is from Carrick et al. (2015). We found no earlier test of the printed vector on these supernovae.

**What would decide.** One survey of the whole sky with one photometric system: 500 to 1000 supernovae between redshift 0.015 and 0.068, 120 to 240 of them below declination -30 degrees. We have 40 there.

## Files
| file | content |
|---|---|
| paper.pdf, paper/ | the paper and its LaTeX text |
| data/results_by_treatment.csv | speed, error and ln B for every sample and treatment, both programs; column "when": listed in the rule, or made after the main number was known |
| data/odds.csv | ln B of the printed flow against universes with the galaxy map, for several samples and strengths of the map |
| data/chance.csv, data/null_speeds.csv | 20,000 artificial skies for each kind of universe: how often they reach the measured value, and the distribution of their speeds |
| data/names.csv | the 867 supernovae and the 318 without a host redshift: name, name in the survey, survey, 1 if ZTF photometry was used |
| data/results_first.json | everything the first program printed for the 30 items of the rule |
| rule/RULE.md, rule/RULE.sha256 | the rule, written before the number was computed, with its checksum (see the note at its top: small parts are left out at marks, and the checksum belongs to the complete file). Nobody outside saw it at the time |
| code/ | all programs |
| logs/ | their output |
| figures/ | the two figures |

ln B is the logarithm of the ratio of the likelihoods of the printed flow and of an ordinary universe. Speeds are those of the sphere of 200 Mpc/h along the printed direction, in km/s.

## Check the numbers of the paper
    python code/check_numbers.py
needs only Python 3. It looks up every number of this work again in the logs and tables and compares it with the text.

## Run everything again
Needs Python 3.10 or later with numpy, scipy, pandas, astropy, matplotlib, and the public tables below in a folder `sources` next to `code`. We found no licence that covers copies of the ZTF and Carnegie tables, so they are not included. The full table of the 867 (name, place, redshift, distance modulus and error, survey, flags) is made on your computer by `code/make_table.py` and lands in `work/table_867.csv`.

| program | what it does |
|---|---|
| first_samples.py, then first_run.py mock, first_run.py real, first_after.py | first program: sample, artificial skies, the numbers of the rule, later checks |
| second_program.py | second program, no shared code |
| third_main.py (first), third_nulls.py, third_ztf.py, third_map.py, third_cf4.py, third_free_of_ztf.py | third program, no shared code, written to attack the result |
| south.py | how many supernovae below declination -30 would decide |
| make_table.py, tables.py, figures.py | the tables and figures |

Each takes between a few seconds and three minutes. Names of files and folders were shortened for publication; the logs come from the programs as they are here. All programs were written with the same AI system, so they are separate but not fully independent.

## The public tables
- ZTF second release: "lite" package from https://ztfcosmo.in2p3.fr/download (Rigault et al. 2025, arXiv:2409.04346). third_ztf.py also reads the folder tables/extra.
- Hawaii Supernova Flows, first release: https://github.com/ado8/hsf_DR1 (MIT licence; Do et al. 2025).
- Carnegie Supernova Project: https://github.com/syeduddin/h0csp, files data/B_all_noj21.csv and results/forBrent/csp_sncoords.csv (Uddin et al. 2024).
- CosmicFlows-4: VizieR catalogue J/ApJ/944/94, table2, rows with DMsnIa>0, columns PGC, 1PGC, Vcmb, DMsnIa, e_DMsnIa, RAJ2000, DEJ2000 (Tully et al. 2023), to find which supernovae are in it, and for the comparison with the 711 inside it. first_samples.py also opens the table of groups (`cf4/groups.tsv`, table "groups" there) but takes nothing from it; an empty file with that name is enough.
- Galaxy map 2M++ (Carrick et al. 2015): https://github.com/KSaid-1/pvhub (MIT licence), files data/2MPP_redshift.txt and data/2MPP_redshift_out.txt.

The files we used:

| file, as the programs want it (folder sources) | bytes | SHA-256 |
|---|---|---|
| ztfdr2/ztfsniadr2_lite/tables/snia_data.csv | 1544020 | 00235b02cea086603fe3e6c7436ae2605e33500fc9c7b661373ac7dcd175fa9e |
| ztfdr2/ztfsniadr2_lite/tables/globalhost_data.csv | 415651 | d042e87d34b54daf62413ee089149c9e929b8ad2ceed1942af94a21730e03a4a |
| hsf/salt_fits.dat | 141097 | b7451a702f35838b54c820e2930eedc949e908579cef41f02ca347ba3faa000a |
| hsf/ebv_fits.dat | 138089 | 6366feb9f6d4e0f9421abdfca47b11e4a1ec3423d6482dec5ca2c025890ab6d3 |
| csp/B_all_noj21.csv | 72952 | 1c0ac0c6557c7309c3168fbc8f580e3578c3404073677eec7bde1cb970292861 |
| csp/csp_sncoords.csv | 13243 | 47b139d672caa21e7cf4375b5e041748efd0cd91bd0b0327b80a750172d830c7 |
| cf4/snia_gal.tsv | 55667 | 51b952c78f545e2ca2c2cc54c6046f901d547572b80f41d342b1384dfc22a7a2 |
| pvhub/2MPP_redshift.txt | 118643392 | cc39a3db9cc02b52afc372bc81d26791c41f81c7991fd118f4388b221c86eecc |
| pvhub/2MPP_redshift_out.txt | 720128 | 2e9d0c2c4e93373742b510871a8be974e9e63d5ed12ba8aa86c4313d932ed542 |
