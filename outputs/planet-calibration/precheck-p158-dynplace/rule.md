# Pass 158 reading rule (written before `dyn_place.py` runs; copied into journal 218)

Question: is the model's dynamic topography under its interiors (pass 157: +162 m weighted over far land in the
35–45 km bins) a placement of the field under the continents, or the elevation selection of far land itself?
Pass 157 compared the model's field over far land (land, selected on height) with Holdt's over all of Earth's
continent (not selected). A field that lifts land selects its own highs into "far land".

Field parts (air-loaded, m, 0 Myr, six development seeds, today's default):
- placed P: the slab flow's coefficients (`flow_topography_alm_m`) synthesised;
- blind B: `dynamic_topography_air_m` − P (the plate-blind rest; independent of the plates by construction);
- swells S: `dynamic_topography_m` − air field × water factor (plumes);
- total F = P + B + S. Earth: Holdt et al. 2022 degree 1–30 (primary; as published), its l 1–3 part (reported).

Masks:
- far land (height-selected): land ≥ 300 km from water next to land, both sides (Earth ice out);
- interior (crust-defined): continental nodes ≥ 300 km from the nearest non-continental node (model: `continental`;
  Earth: non-oceanic CRUST1.0 type, total ≥ 20 km, ice nodes out of the mask but counted as continent for distance);
- each in crystalline 35–40 and 40–45 km bins; gaps weighted by the model's shares of the two bins in that mask.

Q1. G_far = model F − Earth Holdt on far land; G_int = the same on the interior mask.
Q2. G_int split: long (model P − Earth l 1–3) and short (model B + S − Earth l 4–30); S printed on its own.
    Null for B: other seeds' blind fields over each seed's interior mask (30 cross pairs): 95% range.
Q3. Frozen removal of P, B, S one at a time from the 0 Myr surface (sea re-levelled by the mean change under water):
    far land below 200 m.
Q4. Reported: P and B under the interior by distance from the nearest subduction node; Earth's Holdt l 1–3, 4–30 by
    distance from Bird's SUB steps.

Reading (names the next arm):
- G_int ≤ G_far / 3: **selection**. The field's excess under far land is its own height selection, not placement.
  Pass 157's ranking is corrected; the next pass is Earth's thick-interior rest (the −332 m Earth has under
  40–45 km interiors and the column law lacks).
- G_int ≥ 2 G_far / 3: **placement**. The larger of long and short names the arm:
  - long: the slab record's geometry under the continents (where the slab girdle and its return flow sit against
    the continents, by time; candidates the start's record and the lower mantle's memory);
  - short: if B's interior mean lies outside the cross-seed null's 95% range, a coupling to find (defect hunt);
    otherwise the swells if they carry most of it (the plume rule), else the short field's amplitude under
    continents, which Earth does not measure (record, park).
- Between: both named, larger part first.
- One seed alone is not read; the six-seed mean decides. Nothing is adopted in this pass.
