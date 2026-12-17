# Planet layer decision log, 6 Dec

Moved unchanged from `decisions.md` on 16 Dec (pass 233).

## Process and review rules

| Date | Rule | Journal |
|---|---|---|
| 6 Dec | **Broad review recorded (Astra; journal 213):** A1 interiors high at a given crust thickness, no low interior at the start; A2 deep roots scarce, the pressure-density law lowers the high tail; A3 crossings from node-scale continental relief, the thermal water branch's jump at the shore; A4 opening too fast, mostly by normal speed, hiding part of the inland height problem; A6–A8 area-ledger residual, loading sea level not saved, provenance and exporter units. **A5 answered:** Earth's concentration with the ice regions out is 0.436 (the scorecard's 0.388 was unmasked); not a gap | [213](journal/213_2026-12-06_astra-review.md) |
| 6 Dec | Order: (155) `thermal_water_rule` 'below' re-swept on today's default (A3), its V3 update-share band first read over the three control sets on file; (156) A1's matched-crust test, model side, from the start; (157) A2's density law and root footprints; A4 matched ridges' normal and tangential speeds; A6–A8 with the next tooling change | [213](journal/213_2026-12-06_astra-review.md) |
| 6 Dec | **Kept (pass 155): the ledger veto's band is pooled over the default-path control sets on file** (three: passes 139, 149, 154): residual range and update-share range pooled per window and seed set, shares widened by 2 sd (`precheck-p155-below/v3_band.py`). One control set was narrower than the default's own drift (−0.174 against pass 139's −0.167) | [214](journal/214_2026-12-06_pass-155.md) |
| 6 Dec | **Not adopted (pass 155): `thermal_water_rule` 'below'** (Therm Below Sweep, `sweep-20261206-130511` / `-133501`). Fails the towers veto on seed 1001 (8,951 m at −20 Myr); every other veto passes on both sets. Holes −47 / −69, shore step −63 / −82 m, crossings −1.6 / −4.7, land flat. The tower forms from the same state under 'whole' too (8,945 m): the default's merge and foundering path on a sediment-filled basin plate | [214](journal/214_2026-12-06_pass-155.md) |
| 6 Dec | Order: (156) the merge and foundering path that made the tower (fixture first; an integrity fix if a defect), then 'below' again; (157) A1's matched-crust test | [214](journal/214_2026-12-06_pass-155.md) |
