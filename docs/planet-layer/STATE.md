# Planet layer: current state

**12 Dec 2026, pass 192.** [Compacting lake deposits](journal/253_2026-12-12_pass-192.md).
[Fast previews](previews.md) · [Separate follow-up list](follow-up-164.md) · [Gotchas](gotchas.md) · Earlier lists preserved as of 9 Dec.

## Target

Compare against Earth on the same grid relative to sea level. Score land fraction, inland lowlands, dry interiors,
coastline roughness, height distribution, mountains and plateaus. Map quality decides. Investigate any regression in
continental datum level next (user, 26–27 Nov, journals 149 and 152). Report raw and marine readings for both worlds.
The latter raises inland depressions spilling above sea level to their spill height (user, 28 Nov, journal 170).
Preserve historical raw definitions and recompute both readings when revisiting a decision.

## Right now

- No active sweep. Development reference `sweep-20261212-212628/lake_fill_rule-exact`. Use fresh confirmation controls.
- Fixed 80 Ma zero. Verified 85 Myr continuation. Check identity before borrowing generated controls or mature caches.
- Changing mantle support floods more interior but improves late median accuracy. Earth Motion accepts `--checkpoints 130 51`.
- Keep water fixed. Connected coasts avoid the 221 Ma ridge. Fitting the random mantle field leaves a crustal imprint. `--slabs-mean-start` loses lowlands.
- Modern ocean residuals worsen inferred crust. Mapped thermal thickness recovers the sign of a highland contrast, with uncertain overall benefit.
- Adopted exact lake capacity. Old runs read as `linear`. No terrain claim. The late window lost connected lowlands.
- [Next experiment after pass 192](follow-up-192.md) — trace the opposing continental datum gaps and lowland fragmentation.
- `Branch Preview.cmd` runs six mature n = 217 worlds for 40 Myr in about six minutes after a verified build.
- Next unused pre-check seed 1058. G3 sediment attribution open. A7 fixed. User waived independent review on 12 Dec.

## Earlier plan and review checklist (9 Dec)

  **A2 is set aside**; leads: the belt budget replayed on 'transient' runs; 'transient' with the 72.04 km foundering.
- Suture stacking stays open (with A2).
- **Next: pass 164, A1 / G3, evidence checkpoint** (rule first): the interior basin sediment budget. Sediment cover by
  crust bin with its sources and sinks; whether thick interiors ever hold a basin; how long basin floors stay just
  above sea level; the largest connected 0–200 m lowland and the inland-lowland share. **Then:** A4's matched ridges.
  **Progress check:** 157–163 have not moved the target and 162–164 adopt nothing, so **the independent review falls
  due when pass 164 ends**: tell the user then (`reviews/README.md`).
- **Review findings, checklist; tell the user when none is open (CLAUDE.md).** Codex (192): 1 ridges open too much:
  open (with A4). 2 land high, crossings: open (with A1, A3). 3 done (136). 4 rejected (146). 5b borrow check, 5c
  source revision: open (next tooling change). 5a, 5d done. **Ocean (206):** O1 young floor: open (with A4). O2 plate
  births and deaths ungrounded: open. O3 fixed (149). O4 ownership: 'coverage' off; oceanic crust ledger: open
  (tooling). O5 geography: with A1–A3. O6 provenance: with 5c. **Astra (213):** A1 interiors high: open (157 split it; 158–160: not the field's placement, not L; remainder 'half Airy'). A2
  plateaus: open, set aside (161 density law, foundering depth; 162 crust flow removes the roots; 163 transient geotherm: none adopted). A3 shore: done ('below' adopted, 216); crossings: open (with A1). A4 opening speed: open. A5 concentration: answered
  (Earth 0.436 masked). A6 continental area ledger residual, A7 save the loading sea level,
  A8 provenance and exporter units: open (next tooling change). **GPT-6 (222):** G1 root buoyancy: open (163: cold roots kept, not enough; set aside with A2).
  G2 belt budget: answered (162: flow removes the roots, erosion trims the high surface). G3 connected lowlands, interior sediment: open (pass 164).
  G4 dynamic topography: answered (kept; random part an assumption, audit; remainder test, gotchas). G5 provenance:
  with A8. G6 history: noted.
- Sweeps take about 30 minutes per set. Pre-check seeds used through 1056. Next unused is 1057.

## The model

`PARAMS` in `packages/planet-tectonics/src/planet_tectonics/params.py` are the model (a bare `simulate_plates`
run): n = 217 (46 km), 1 Myr steps, 250 Myr from a supercontinent; values' sources in `docs/planet-parameter-audit.md`.
Since pass 112 the world reads the plate rasters by conservative remapping ('overlap'; thermal age at the nearest plate
node since 115). The return is material-aware and closed per plate; the rift strains by the opened area. Elevation:
thickened crust, its densified root and sediment on a Te 30 km plate; thinned crust, L and the field local. Merges
carry hidden suture crust into the plate above; isolated hidden nodes keep their column (passes 125–126). Surface
processes carry solid volume; each node's surface follows its column (pass 132). Docked arc crust spreads over at
least its own area (pass 139). Continental splits at Earth's rifted margin counted once (pass 149). The speed law reads boundary lengths as contours (pass 154).
Merges move the small plate's crust whole; the thermal term is water-loaded only below the sea (pass 156). Old runs: `crust_review.PREDATING`.

## Scorecard against Earth (headline)

Lake Capacity Sweep, −40 to 0 Myr, six development worlds, fresh control → default. Areas in million km².
See [pass 192](journal/253_2026-12-12_pass-192.md) for endpoints, uncertainty and Earth Start.

| Measure | Raw, linear → exact | Earth | Marine, linear → exact | Earth |
|---|---:|---:|---:|---:|
| Land, % | 26.91 → 27.05 | 28.09 | 27.39 → 27.48 | 28.35 |
| One-cell islands | 180 → 173 | 29 | 178 → 171 | 28 |
| One-cell holes | 37 → 41 | 13 | 1 → 1 | 0 |
| Coast crossings per million km² | 23.57 → 25.21 | 19.14 | 21.51 → 23.29 | 17.87 |
| Median shore step, m | 125 → 119 | 132 | 134 → 125 | 142 |
| Land on islands under 100,000 km², % | 1.52 → 1.41 | 1.15 | 1.48 → 1.39 | 1.14 |
| Low flat interior, % of land | 9.39 → 8.91 | 14.24 | 11.71 → 10.90 | 15.73 |
| Land ≥ 300 km inland, % | 59.54 → 56.43 | 62.11 | 65.39 → 61.67 | 66.08 |
| Inland below 200 m, % of inland | 9.80 → 10.62 | 19.39 | 15.61 → 15.91 | 22.51 |
| Land below 200 m, % of land | 27.61 → 28.73 | 29.71 | 28.54 → 29.74 | 30.32 |
| Largest 0–200 m lowland | 11.00 → 8.15 | 11.00 | 12.15 → 9.23 | 12.10 |
| Land median, m | 480 → 469 | 379 | 469 → 458 | 374 |
| Land p99, m | 2,695 → 2,913 | 4,680 | 2,687 → 2,905 | 4,675 |
| Land ≥ 2 km, % | 3.38 → 4.46 | 5.51 | 3.32 → 4.39 | 5.46 |
| Land ≥ 4 km, % | 0.12 → 0.13 | 1.90 | 0.12 → 0.13 | 1.89 |
| Largest area ≥ 4 km | 0.090 → 0.056 | 2.10 | 0.09 → 0.06 | 2.10 |

The lists below retain their 9 Dec measurements and ordering. Use the table above for current results.

## Open problems (plate stage), in order

1. **The land's middle stands high and the interiors have lost their lowlands.** Normal-crust land stands high, thin
   coastal crust low (117–121); the flexed law is too wide and steep on Earth's columns (123). Lowlands lack connected
   extent (5.3 against 10.8 Mkm²) and inland reach; thick interiors are bare (43 m of cover on 40–45 km crust against
   ~500 m) while 30–35 km crust sits 20 m above sea (222, G3): the interior sediment budget is next after 162.
2. **Rough coastlines.** 209 sub-sea basins (Earth 32); 'below' adopted (holes 145 → 109, shore step 213 → 152 m);
   lone specks are the island excess's material (138); sliding boundaries alias (140); 'coverage' off.
3. **Plateaus: thick crust stands low and the thickest roots are missing.** 55–65 km crust 1.0 km below Earth's, in
   the law (161); no crust ≥ 70 km (Earth 0.70 Mkm²). The steady-geotherm crust flow removes the excess above 65 km
   within ~1 Myr (162); a transient geotherm keeps some cold roots but far from Earth's (163). Set aside after 161–163;
   next caps to book: foundering at 65 km and erosion above ~3 km.
4. **The ocean basin.** Ridges open 1.5–1.9× Earth's (147, 206), by length and speed on the generated geometry,
   not the speed law's input scale (154). Floor over 180 Myr too; transforms reset 2.2–2.9 Mkm² (140); the deep
   floor too smooth within age.
5. **Long runs** (116, journal 162): crust −3% at 250 Myr, −21% at 1 Gyr (arcs add a third of Earth's ~3 km³/yr);
   plates multiply (8 → 112 in 1 Gyr); nothing gathers continents. 2.7 Gyr needs a secular model.
6. Parked: the short dynamic field's amplitude under continents (158; Earth does not measure it); the passive edge (0.56× Earth's); plate pieces' T2–T4 FAIL (scored).

## Later stages (recorded, not worked on now; journal 151 §6, `planet-ideal-flow.md` S4 / S7)

- **Landscape:** the largest loss in the finished terrain (seed 1001: 4,448 m forcing alone, 638 m finished); test the
  incision law on Earth first; its handoff lacks a thermal term (Codex 5a). Secular model deferred (28 Nov); meso to
  be redone (5d); ice with climate. **Other land fractions** (user idea, 4 Dec; option, off). Queued: `gotchas.md`.

## Where things are

| What | Where |
|---|---|
| working rules | `CLAUDE.md` (repo root) |
| decisions (one row each), the journal (one file per pass), traps | `decisions.md` and archives, `journal/`, `gotchas.md` |
| code, scripts, data, commands | `docs/project-map.md` |
| independent reviews: the procedure and new reviews (local only) | `reviews/` (`README.md`, `TEMPLATE.md`, `YYYY-MM-DD-reviewer/`); earlier ones in `docs/review/`, `outputs/review-astra/` |
| probes of each pass | `outputs/planet-calibration/precheck-pNNN-*/` (the pass's journal names its folder) |
| sweeps and their reviews | `outputs/planet-calibration/sweep-*/`, `reviews/` inside; one root `.cmd` each |
