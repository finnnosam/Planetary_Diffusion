# Independent review harness

Point a fresh chat at this file to run an independent review of the planet generator. Everything a reviewer needs is
here or linked from here. The working sessions (the agent that does the numbered passes) do not run reviews
themselves (user, 3 Dec 2026). Reviews happen in a fresh chat with no memory of the work, so they can disagree with it.

## What the project is, in four lines

A generator of realistic Earth-like planets. The current stage is plate tectonics (`packages/planet-tectonics`: grid
n = 217, about 46 km cells, 250 Myr from a supercontinent). The target is what a person would see on the map against
Earth on the same grid (ETOPO, ice regions left out), relative to sea level:
- **how much land** there is;
- **where it is**: broad inland lowlands, dry interiors, coastline roughness;
- **how high it is**: the land's height distribution, mountains, plateaus.

## The procedure

1. **Read [BRIEF.md](BRIEF.md).** It says when the brief was written, which runs to look at, and the focus question,
   if there is one. A review without a focus question looks at the whole target. The brief states its question
   neutrally; it is not a finding.
2. **Make the review folder** `reviews/YYYY-MM-DD/` (today's date; add `-b` if one exists).
3. **Read code and data first.** Read the code in `packages/` and `scripts/`, the saved runs the brief names, and the
   Earth references. Form your own view before you read any of the project's notes. Don't open these yet:
   - `docs/planet-layer/STATE.md`;
   - `docs/planet-layer/journal/`;
   - `docs/planet-layer/decisions*.md`;
   - `CLAUDE.md`'s history.
   Write probes as you need them (below).
4. **Write `first-read.md`** in the review folder **before** opening the notes: what you read, what looks right,
   the largest failures ranked by how much of the map they touch, and their suspected causes, with numbers. This is
   what makes the review independent. Don't edit it afterwards. Corrections go in the report.
5. **Then read the notes:** STATE, the journal entries STATE points to, `decisions.md` (grep it before recommending
   any setting, so you don't re-propose one already rejected), and `docs/planet-layer/gotchas.md`.
6. **Probe further** where the notes and your reading disagree. Mark probes made after reading the notes as such.
7. **Write `report.md`** in the review folder from [TEMPLATE.md](TEMPLATE.md).
8. **Commit and push** (see Git below). Your final message in the chat is a short summary: the answer to the focus
   question with its key numbers, the top findings, and the recommended next step. The user carries it to the working
   session.

## Rules

- **Don't change the model.** No edits to `packages/`, `scripts/`, `tests/`, `params.py`, the root `.cmd` files, or
  the notes (STATE, journal, decisions, gotchas, project map, audit). The working session acts on the review and
  writes the journal entry about it.
- **Seeds.** Development seeds 1001–1006 only. Never use, probe or tune on confirmation seeds 2001–2006: they are kept
  for confirming predictions. Fresh trajectories, if you must run any, use an unused seed. STATE names the next one
  (`Next pre-check seed`). Read STATE only after `first-read.md` is written, so ask the user for the seed instead if
  you need it before then.
- **Values come from Earth measurements or from mechanisms.** Don't recommend fitting a value so that an output lands
  in a band, and don't recommend locks, frozen signs, projections or scale hacks.
- **Judge on numbers**, on all six seeds, with paired differences where the effect is small. Use pictures only with
  enough colour levels (`elevation_shading.CMAP`). Don't judge on the land median alone, or on one seed.
- **Weights and samples.** When you compare against an Earth sample (cosmogenic basins, profiles, points), say how it
  is weighted and test whether the verdict survives another weighting. A comparison of the planet's areas against a
  sample's points can flip with the weights.
- **Verify before you claim.** Separate what you measured from what you suspect. Give a file and line for claims about
  code.

## Running things

- Windows machine (16 threads, 32 GB). Run everything from the repo root:
  `.venv\Scripts\python.exe -B reviews\YYYY-MM-DD\p1_name.py`. Python 3.12 with numpy, numba, ducc0, matplotlib and
  rasterio; there is no scipy or scikit-image.
- `planet_grid.paths` resolves `data/` and `outputs/` from the working directory. Earth data is in `data/`; no data
  server is reachable. If a dataset is missing, say so and ask the user.
- Set `NUMBA_NUM_THREADS=2` for any model replay. Runs repeat exactly at two threads. A full 250 Myr trajectory takes
  about 25 minutes, so avoid replays unless the saved snapshots can't answer the question. If you do replay a saved
  run, check it against the run's saved snapshots, as
  `outputs/planet-calibration/precheck-p135-p4/replay.py` does.
- Run long jobs in the background with a log.

## Where things are

| What | Where |
|---|---|
| model parameters (the default model is a bare `simulate_plates` run with these) | `packages/planet-tectonics/src/planet_tectonics/params.py` |
| the plate step: motion, rifts, collisions, isostasy, surface processes | `packages/planet-tectonics/src/planet_tectonics/` (`sim.py`, `plates.py`, `isostasy.py`, `surface.py`, `lithosphere.py`, `deep_crust.py`) |
| erosion and deposition kernels on the graph | `packages/planet-landscape/src/planet_landscape/graph_landscape.py` |
| the standing reviews every sweep runs (geography, hypsometry, budgets) | `packages/planet-reviews/src/planet_reviews/` |
| Earth on the same grid (ETOPO elevation, sea-floor age, GlobSed) | `outputs/planet-reference/` (`earth-n217.npz` and others) |
| Earth datasets (CRUST1.0, Hoggard lithosphere, Bird 2003 plates and orogens, OCTOPUS basins, …) | `data/`; list and sources: `.venv\Scripts\python.exe -m planet_earth.manifest` |
| a loader of Earth's columns and the planet's on the nodes | `outputs/planet-calibration/precheck-p82-stepback/common.py` |
| saved sweeps: one folder per arm, `seed<s>/snapshots/t<time>.npz`, `run.log`, `stats.json`; the sweep's reviews in `reviews/` | `outputs/planet-calibration/sweep-*/` |
| what each script, launcher and probe folder is | `docs/project-map.md` |
| where each parameter value comes from | `docs/planet-parameter-audit.md` |

The brief names the sweep that holds today's default. Snapshot fields include elevation relative to sea
(`elevation_m`), `sea_level_m` on the datum, `continental`, `crust_thickness_m` (crystalline), `sediment_m` (solid) and
`sediment_bulk_m`, `orogeny_age_myr`, `lithosphere_age_myr`, `ocean_age_myr` and `dynamic_topography_m`.

## Git

The repository is public. Commit only text you wrote in the review folder: `.md`, `.py` and `.ps1` files. The
`.gitignore` keeps printouts, arrays and images in `reviews/*/` out of git. Commit in one commit with a subject of a
few words, such as "Independent review, 3 Dec", then push to `origin main`. If the push fails, say so; never force.
Don't commit anything outside your review folder.

## Past reviews

| Date | Report | First read and probes |
|---|---|---|
| 22 Nov 2026 | [docs/review/2026-11-review.md](../docs/review/2026-11-review.md) | `outputs/review-astra/` |
| 27 Nov 2026 | [docs/review/2026-11-27-review.md](../docs/review/2026-11-27-review.md) | `outputs/review-astra/2026-11-27/` |
| 28 Nov 2026 | [docs/review/2026-11-28-review.md](../docs/review/2026-11-28-review.md) | `outputs/review-astra/2026-11-28/` |

New reviews live in `reviews/YYYY-MM-DD/` (report, first read and probes together). Read past reviews only after your
`first-read.md`; their findings may since have been acted on (the journal says how).
