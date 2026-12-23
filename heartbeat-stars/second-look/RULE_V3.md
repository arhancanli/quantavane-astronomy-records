# Rule of the hostile check of the published paper (version 2, 62 A / 7 B / 27 C), frozen before any new picture was drawn
Written 24 Dec 2026 (clock in RULE_V3.sha). Seen before the freeze: the paper, full2/STATE.md and NOTES.md, the two codes for pictures (code/look.py, full2/code/look2.py), and that three stars stand in Kadlec's table with the tiers "rejected edge or gap" (365489252) and "eclipse at periastron" (51223058, 405590521). NOT seen: any unbiased picture of the 97 stars, any heat-only fit of the 97 stars, Kadlec's definitions of these tiers.
## 1. A star stays in class A only if ALL hold
1. LOOK: the unbiased picture (kind of look2: no model drawn or used, each stretch loses one straight line, one colour a passage, black = median of the passages) is judged clear in a blind series that passes its mark (section 2).
2. TWO PROGRAMS: the first program passes the printed rule (z > 2, time, positive tide, sin2i < 1.15, two passages, direction), and the second program says "pulse at predicted time" for the true time. "Unclear" is not agreement: such a star goes to C.
3. LISTS: no list of others contradicts it with a reason that holds. "Holds" is decided by our own numbers:
   - reason "edge or gap": holds if the first program no longer passes the printed rule after all points closer than 0.5 day to an end of a stretch of data (gap > 0.3 day or sector change) are thrown away.
   - reason "eclipse at periastron": holds if, after the points in the dip near closest approach are cut out, the first program no longer passes the printed rule; or if a dip of free place, width and depth plus light and heat of the companion, without tide, fits as well as the same model with the tide (gain of the three tidal terms below 9 in the statistic of section 4).
   - any other reason: written down, tested, and told.
The published conditions "position good" and "not ruled by eclipses" stay as they are.
A star that fails goes to C with the reason; if it fails only because eclipses rule the light, to B.
No star is moved UP by this check, whatever its picture shows (that would be choosing after seeing). C stars whose picture is clear are only counted.
## 2. The look
Panels, in random order (seed from the system, not printed), only a number on each: all 97 stars that were inspected for the paper, folded on the orbit found by the first program; at least 60 scrambled curves = light curves of the same 97 stars searched and folded with the orbit of another star by the same program (as in scramble.py); 30 shifted copies = curves of the class A stars at the right period with the time moved by 0.25 to 0.75 of a period; 12 stars a second time.
Marks: y = the same shape comes back near phase 0 in most of the passages; e = the same, and sharp dips (eclipses) are visible; m = cannot say; n = nothing comes back near phase 0 (also: a clear shape elsewhere). y and e count as clear.
The marks file is hashed before the key is opened. Marks: at most 3 of the scrambled and at most 2 of the 30 shifted copies called clear; at least 9 of 12 repeats alike (clear / m / n). If one of the first two fails, the look is void: then the words "clear on inspection" must leave the paper and class A rests on the numbers alone, and that is said.
m or n for a class A star = not clear = leaves class A.
## 3. The eye against the numbers
Counted from the files: how many of the 230 tested stars are in the lists because of the eye, how many stars the eye removed, how many A stars would be A by numbers alone (rule, second program, position, eclipses).
## 4. Light and heat of the companion without a tide
Test of full2 (code/fakes.py), unchanged: the statistic is ln((1-heat)/(1-tide)) x n / 6, less than 9 = fits as well without a tide. A star with this mark KEEPS its class (its pulse is real and on time), but gets the note "h" and the text must say that the light alone does not show the tide for it. The number is told whatever it is. If more than a third of class A has the mark, the title and the abstract must say "candidates" or give the number of the rest beside it.
## 5. Who was first
A list counts as earlier if its public deposit is dated before 23 December 2026 (date read on the record itself or in the DataCite entry). Every star that stands in an earlier list as heartbeat candidate, confirmed or possible, gets the mark "f" and the list is cited. A star that stands there only as rejected or as an eclipse is named with that verdict.
