# Pass 159 reading rule (written before `interior_rest.py` runs; copied into journal 219)

Question: Earth's far land on 40–45 km crystalline crust stands 332 m below the model's column law (pass 157; 35–40 km:
−27 m). Weighted by the model's bin shares, Earth's rest is what the model's interiors would need to lose to stand
like Earth's at matched crust. Is it (a) selection on CRUST1.0's own thickness errors (a cell whose thickness is
overstated lands in the thick bin and reads low against the law), (b) the lithosphere beyond the model's frame (the
cap at the oldest class, 177.74 km; or the L product), or (c) neither (pass 123's "added crust stands about half
Airy height", unexplained)?

Priors, recorded so they are not re-derived: pass 123's instrumented slope (independent Moho) kept the law too
steep on the lower 48 and AusMoho points (−113 / −77 m/km); uncapping L and the four Hoggard products each moved
that slope by under half; pass 127: CRUST1.0's layered density does not vary with thickness. This pass reads the
level in the bins pass 157 used, on far land and on the crust-defined interior (pass 158), not the slope.

Terms: pass 157's (`precheck-p82-stepback/common.py` `earth()`): rest = ETOPO − (Airy + densification + sediment +
lithosphere C), C from Hoggard SL2013sv clipped to the frame. Independent thickness: Szwillus et al. 2019 (kriged
GSC; depth below sea level, so crust = Moho + elevation; crystalline = that − CRUST1.0 sediment). Szwillus shares
source data with CRUST1.0, so its errors are partly shared: the cross-binning understates noise (conservative
toward "not noise").

R0 = Earth's weighted rest as in pass 157 (CRUST1.0 rest, CRUST1.0 bins), weights the model's bin shares (far land
0.613 / 0.387, interior 0.692 / 0.308).

Q1 (noise): the CRUST1.0 rest binned on Szwillus crystalline thickness (R_x); also the Szwillus rest binned on
Szwillus (reported).
Q2 (lithosphere): R0 with C unclipped (SL2013sv), and with each of CAM2016, 3D2015-07Sv, SLNAAFSA, clipped and not.
Q3 (reported, decides only under (a)): pass 157's mix / height split with Earth binned on Szwillus.

Reading, on far land (the interior mask reported beside it; if the two disagree in their outcome, both are written
and the far-land one decides, as pass 157's target measure is far land):
- (a) noise: |R_x| ≤ |R0| / 3. Earth's matched-crust rest is CRUST1.0's own selection; Q3 then says whether pass
  157's height part survives (height ≥ 2/3 of the gap: the model's own interior height, next the model's rest by
  setting; mix ≥ 1/3: the interiors' crust mix, next where the model's thick interior crust comes from).
- (b) lithosphere: a variant that brings |R| to ≤ |R0| / 3 with Szwillus-binning not doing so. Next arm: the model's
  lithosphere under thick interiors (its L spread with crust beyond the frame's class mean).
- Both reach ≤ 2/3 of |R0| but neither ≤ 1/3: both named, the larger reduction first.
- (c) neither reduces |R0| by a third: the rest stays Earth's unexplained (recorded with pass 123); next is A2
  (the density law and suture stacking).
Static, Earth only (Q3 reads the model's saved 0 Myr snapshots). Nothing is adopted.
