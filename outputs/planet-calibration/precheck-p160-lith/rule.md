# Pass 160 reading rule (written before `lith_by_crust.py` runs; copied into journal 220)

Question: pass 159 named the lithosphere for Earth's thick-interior rest, but on one product of four (SLNAAFSA
uncapped). Does the model's lithosphere term C under its 35-45 km crust stand above Earth's by enough to matter
(a third of the model's matched-crust height excess, ~150 m weighted: 50 m), and if so, is it the cap (the model's
L cannot exceed the 'lamb' frame's top, 177.74 km, the oldest class's mean; collisional thickening is bounded there
too) or young lithosphere under thick crust (resets)?

Model: L and C from the saved thermal age (`lithosphere_age_myr`, the run's frame), six development seeds, 0 Myr.
Earth: Hoggard et al. 2020's four products (SL2013sv, CAM2016, 3D2015-07Sv, SLNAAFSA), uncapped, C = -k (L - ref)
with the frame's k and reference; CRUST1.0 crystalline bins (pass 159: Szwillus binning leaves the split's reading).
Masks: far land (deciding, as pass 159) and the crust-defined interior (reported), ice out.
Weights: the model's 35-40 / 40-45 km shares in the mask.

Q1. Per crystalline bin (<30 ... >=50 km): mean L, share at the model's cap (>= 177.7 km) or above it on Earth,
    share below 112 km (younger than ~100 Ma on the frame); dL/dT (area-weighted slope, 30-50 km).
Q2. G_C = weighted (model C - Earth C), per product uncapped and its median over the four; split into
    G_cap (against Earth's C clipped to the frame) and the cap's part (Earth uncapped - clipped).
Q3. The model's 35-45 km nodes: share at the cap, share below 112 km, and their mean thermal age.

Reading:
- G_C (median product, far land) < +50 m: the lithosphere does not hold a third of the excess on the median product;
  pass 159's lead is product-specific. Next: A2 (the density law and suture stacking).
- G_C >= +50 m and the model's share at the cap in 35-45 km >= 0.25: the cap binds. Next arm: the bound of thickened
  and old lithosphere from Earth's measured thickest stable root instead of the oldest class's mean (built, swept).
- G_C >= +50 m and the share at the cap < 0.25: young lithosphere under thick crust. Next: the resets under thick
  crust (orogeny, arc), by time.
Static. Nothing is adopted.
