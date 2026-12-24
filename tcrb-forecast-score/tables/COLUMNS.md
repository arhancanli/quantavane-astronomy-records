# Columns

**forecasts.csv** `number` 1 to 38 first list, 39 to 55 added later. `star`, `case` (one eruption of one star). `method` the reasoning behind the date. `printed` the words or numbers in print. `form`: error (date with an error), range, date (no error), list of dates, words, or "scatter, no forecast". `centre`, `error`, `from`, `to` in years, as we read them. `issued` date of print, in years. `came` date of the eruption, empty if none has been seen. `read` what we read of the source. `source`, `identifier` (DOI, arXiv or series number). `list` first list or added later. `remark`.

**finished.csv** forecasts with a printed error whose eruption came. `came` in years, `years_after_the_date` negative if early, `printed_errors` the same in units of the printed error.

**countings.csv** `counting` how the eruptions are counted, `forecasts`, `eruptions`, `inside_one_error` (weight; each eruption counts one, shared by its forecasts), `K` the factor by which printed errors must grow so that 68.3 per cent lie inside, `K_low` and `K_high` its 95 per cent range from resampling the eruptions, `when`.

**chances.csv** `law` of the intervals, `learnt_from` which novae teach the scatter, `record` of T CrB: A = 1866 and 1946, B = 1787 too, C = 1217 too, mix = weights 1/2, 1/4, 1/4 updated with the silence. `date` in years, `chance` that the star has erupted by then, given its silence until 2026.98.

**variations.csv** the same for the end of 2027, 2029 and 2031, with further choices. **windows_2027.csv** chance that the eruption falls into a window, for the mixture and for 1866 and 1946 only. **silence.csv** chance, per record, of the silence from 1946 until now.
