# Planetary Diffusion: working notes for Claude

The goal is a generator of realistic Earth-like planets. The current focus is the plate-tectonics stage
(`packages/planet-tectonics`, 46 km grid, 250 Myr). Later stages (landscape, meso, climate) wait until it is good.
Claude works here as Claude Code on the owner's Windows machine (16 threads, 32 GB, RTX 3070), in this repo.

## Start of a session

Every session starts fresh. What carries over is only what is in files: this `CLAUDE.md` and the notes it points to,
all in git. Claude Code's automatic memory is off for this project (`.claude/settings.json`), so nothing is kept
anywhere else; if something should last, it goes into the notes. If the user finds a session acting on something
these files don't say, check `/context all` for other memory files (a `CLAUDE.md` in a parent folder or in
`~/.claude/`).

1. Read `docs/planet-layer/STATE.md` (one page: target, scorecard, what is running, what is next).
2. Read only the journal entries and files STATE points to. Search `docs/planet-layer/decisions*.md` with grep
   before proposing a setting, so you don't re-propose something already rejected.
3. `docs/planet-layer/gotchas.md` collects the traps found so far (numerics, borrowing, reviews, reading Earth data).
   Read the parts that touch what you are about to change.
4. Then do the next pass. The user's opening message is usually just "Continue" (or "next pass", "go on"): that
   means do the next pass, numbered one after the last journal entry, on what STATE's "Right now" names as next. If
   a sweep is still running, check on it first. Don't ask the user what to work on; STATE says.

Other references: `docs/project-map.md` (code, scripts, data), `docs/planet-parameter-audit.md` (where each value
comes from), `docs/planet-ideal-flow.md` (the design of every stage), `docs/contracts/` (what each stage hands on).

## The target

What a person would see on the map, against Earth on the same grid (ETOPO, ice regions left out), relative to sea level:

- how much land there is (land fraction);
- where it is: broad inland lowlands and dry interiors, coastline roughness (land-water crossings, one-cell holes and
  islands);
- how high it is: the land's height distribution, mountains and high plateaus.

These are measured by `planet_reviews.geography` and the hypsometry reviews, which every sweep runs. The continents'
level on the datum (height against the fixed 0 m, not against the model's sea) is a **diagnostic**: it tells whether
missing land comes from continents standing too low or from the sea standing too high. When a change improves the
target but worsens the datum level, the target decides; the regression becomes the next problem.
(User, 26 Nov, journal 149. Changing the target itself is the user's decision.)

## How the work is judged

- **Realism from mechanism or measurement.** Any part of the model may be added, changed or removed if it moves toward
  realism. Values come from Earth measurements or from a mechanism. Fitted values are a last resort, and so is
  calibrating a mechanism's gain against Earth: fitted values interact, so each new one throws off the ones fitted
  before it. Never fit a value so that an output lands in a band.
- **Fix the reading rule before the runs.** Write the question, the pass bands and the rule that will decide in the
  journal before starting a sweep or a probe. Reading an arm is not adopting it.
- **Vetoes are integrity only:** pytest; the elevation gates (±300 m on 6 of 6 seeds); the ledgers close (V3); no
  runaway plates (detached area ≤ 0.01 per seed); no towers (highest node ≤ 8,850 m, or no higher than the control's).
  Everything else is scored and reported. An arm that is more realistic and passes the vetoes is adopted even if a
  score gets worse; that score becomes the next thing to work on.
- **Seeds.** Sweeps decide on development seeds 1001–1006, never on one seed. Effects smaller than the drift between
  runs are measured paired, on the same states. Don't pool one run's epochs as independent samples.
- **Confirmation seeds 2001–2006** are never used for design, probes or tuning. Before adopting a change for its
  terrain, write its prediction (which measures move, which way, roughly how far; masks; endpoint and window) in the
  journal, then run control and arm on 2001–2006. When the prediction is written before the development sweep, run
  both seed sets in the same sweep and read the development seeds first. A failed prediction is reported and the change
  is not adopted for its terrain. Defect fixes and integrity-only changes need no confirmation.
- **A pass ends** with something built and swept, adopted, or a finished evidence checkpoint (a causal comparison read
  against a question fixed beforehand, whose result names the next arm). "Implemented correctly; geography benefit
  unresolved" is an allowed ending: the option stays built and off. Don't re-aim a built candidate: sweep it.
- **Independent review** every ~15 passes, or when several passes go by without progress on the target. Reviews run in
  a fresh chat the user opens on [reviews/README.md](reviews/README.md), never inside a working session (user, 3 Dec).
  When one falls due, tell the user it is ready. The user may supply a neutral question to the review chat; otherwise
  the reviewer assesses the project broadly. When the report comes back, record it in a journal entry and act on it.
  Keep its findings as a checklist in STATE (each open, or gone through: fixed, adopted, rejected or answered with
  evidence, or deferred to a later stage by a recorded decision). When the last one is gone through, tell the user in
  that pass's final message (user, 4 Dec).
  This replaces the old self-run step-back.
- **Avoid:** learned planners above ~100 km (mechanism above ~100 km, learning below); artificial constraints (locks,
  frozen signs, projections, mean conservation); scale hacks; reading a band selected on elevation as the cause of its
  own excess; judging on land median alone or on one seed; a conditional texture score without its qualifying area.
- Judge terrain on numbers, or on pictures with enough colour levels (`elevation_shading.CMAP`).

## What goes to the user

Only decisions that cannot be undone cheaply, change the goal or the target, or need something only the user has
(large downloads, money, a long non-routine run such as 500 Myr). Everything else Claude decides by the goal and these rules
and writes the reasoning in the journal. Routine sweeps, tests and probes Claude runs itself.

## Running things

- Python is `.venv\Scripts\python.exe` (Python 3.12; numpy, numba, ducc0, matplotlib; no scipy or scikit-image, so
  planet code stays on those). Run everything from the repo root: `planet_grid.paths` resolves `data/` and `outputs/`
  from the working directory.
- Run `.venv\Scripts\python.exe -m pytest -q tests` for the full test suite. A sweep runs `PLANET_TESTS` from
  `scripts/run_sweep.py` on eight pytest-xdist workers at two Numba threads each. It runs serially if pytest-xdist
  is unavailable. The latest regular sweep's tests took 1:26.
- Earth references on the same grid are in `outputs/planet-reference/` (`planet_earth.reference`).
  Downloads below 500 MB may proceed without asking (user, 12 Dec). Ask first for 500 MB or more.
  Count related files together and keep downloaded datasets in ignored `data/`.

### Plate sweep workflow

- Use `Earth Start.cmd` as a routine historical comparison for changes to terrain or plate motion.
  Run `--initial-only` for the fast 250 Ma test and the full trajectory for a candidate going to a decision.
  Starting crust uses 250 Ma PALEOMAP ranks. Assess predictions after initialization. Use
  `--replay` to compare free and prescribed motion for ten Myr and `--independent` for the old free start.
  Use `--arm key=value` to test an option with crust inferred under the reference physics.
  `Earth Motion.cmd` runs the full free and approximate prescribed pair. Its synchronized atlas
  is in `comparison/index.html`. Both launchers accept an optional prior with `--slabs`.
  See [historical motion](docs/project-map.md#historical-motion-and-mantle-history) for data and limits.
  This is a separate diagnostic. Keep the six-world decision and confirmation rules below.
  Regular sweeps include first and last map statistics under `reviews/atlas_terrain.json`.
- For quick development checks see [fast plate previews](docs/planet-layer/previews.md). Use
  `Surface Preview.cmd` for immediate effects and isolated erosion on saved n = 217 endpoints.
  `Branch Preview.cmd` tests changes on six mature worlds over 5–40 Myr at n = 217.
  `Plate Preview.cmd` supports prefixes and coarse tests. At n = 96 the root response reversed and
  the default exceeded the peak limit. Keep all decisions on the standard sweeps below.
- Keep the sweep in a root `.cmd` with its reading rule in the `rem` header. Launch it through `scripts.run_sweep`
  and pass the printed sweep directory to any extra probes. See [Transfer Sweep.cmd](Transfer%20Sweep.cmd) for an
  example with separate development and confirmation runs.
- Use development seeds `1001`–`1006` and reserve `2001`–`2006` for confirmation. The standard sweep uses grid 217
  and two threads per trajectory. The defaults are 250 Myr and `--save-every 5` in the final 40 Myr. Older epochs
  save every 10 Myr.
  `--workers 8` sets the simulation pool on this machine. The standard reviews run two at a time against the exact
  sweep directory. Use `--review-workers 1` for serial reviews.
- Set `--control` to the **new sweep's arm folder name**. `--grid KEY=V1,V2` varies one parameter, and
  `--grid K1,K2=A1:A2,B1:B2` keeps paired values together. Separate `--grid` arguments are crossed. Folder names include
  only varying parameters, with `combo-NN` as the fallback for long or duplicate names. A one-arm grid uses
  `combo-01`, and a run with no grid arguments uses `defaults`.
- With a matching finished reference, pass its **arm folder** as `--identity` and add `--borrow-control`. The
  reference must cover every requested seed and match the duration and save cadence. The first listed seed is
  rerun by default. Use `--check-seeds` for a different or larger check. If the shared outputs match, the runner
  hard-links the remaining control data where possible and copies files when linking fails. If the check differs,
  it runs the remaining controls. A missing seed or mismatched duration or cadence is rejected before simulation.
  Use the matching confirmation reference for confirmation seeds. Run fresh controls when a suitable reference
  is unavailable by retaining `--control` and omitting `--borrow-control`. Include `--identity` only when there
  is a reference to compare against.
- The current default's references (pass 164 adds `water_load_rule` 'displaced' to pass 156's
  `merge_weld` 'shares' and `thermal_water_rule` 'below', on pass 154's
  `boundary_length` 'contour', pass 149's `rift_table` 'first', pass 139's `dock_spread` 'area', pass 132's
  `kernel_units` 'column', pass 126's ledger fixes and pass 115's overlap, plates and `therm_read` 'nearest') are
  `outputs/planet-calibration/sweep-20261211-174751/water_load_rule-displaced` for development and
  `outputs/planet-calibration/sweep-20261211-181820/water_load_rule-displaced` for confirmation. Pass
  that arm folder as `--identity`; the new sweep's control keeps its own grid name (e.g. `--grid X=old,new --control
  X-old`), as passes 149 and 154 did. The ledger veto reads the pooled band (`precheck-p155-below/v3_band.py`) over
  the default-path control sets and the one-sided event-term check (`precheck-p156-merge/v3_terms.py`). They
  carry `dock_stats`. The basement check is
  `precheck-p115-basement/ocean_thin_net.py` (deficit below 7 km net of booked erosion), not pass 112's `ocean_thin.py`. Check [STATE](docs/planet-layer/STATE.md) for the adopted settings before choosing a reference.

This PowerShell command replays the two-arm development comparison used to measure regular sweep wall time.

```powershell
$env:NUMBA_NUM_THREADS = '2'
$control = 'remap_rule-overlap_rift_area-plates'
$reference = "outputs\planet-calibration\sweep-20261127-192554\$control"
& '.\.venv\Scripts\python.exe' -u -m scripts.run_sweep --name transfer-replay `
    --grid 'remap_rule,rift_area=overlap:plates,nearest:world' --seeds '1001,1002,1003,1004,1005,1006' `
    --workers 8 --control $control --identity $reference --borrow-control
```

- Tell the user when a sweep starts. In Claude Code, use a titled tab in the user's Terminal panel when available
  and follow it with `read_terminal`. Otherwise, use a persistent terminal process with a log and follow it through
  the reviews. For a launcher that ends in `pause`, use `cmd.exe /c 'call ".\Transfer Sweep.cmd" < NUL'`.
  The `.\` works when the shell sets `NoDefaultCurrentDirectoryInExePath=1`.
- Budget about **25 minutes** for a regular two-arm, six-seed sweep that borrows five controls. The measured run
  finished in **23:29** (1:26 tests, 19:32 simulation and borrowing, 2:31 reviews). Running all 12 trajectories from
  scratch on eight workers takes two waves and is estimated at **about 40 minutes**. [Measured sweep](docs/planet-layer/journal/157_2026-11-28_sweep-speed.md#identity-and-regular-sweep)
- Keep the exact path printed by the runner under `outputs/planet-calibration/` (or `PLANET_OUTPUTS/planet-calibration/`).
  The arm names and settings are in `sweep.json`, results in `results.json`, and trajectory logs in
  `<arm>/seed<s>/run.log`. Read those logs for `RuntimeWarning` and `nan`. Check `<control>/borrowed.txt` and
  `borrowed.json` for the check-seed verdict and reused seeds. Review logs, `status.json` and `timings.txt` are in
  `reviews/`. Read the `IDENTICAL` or `DIFFERENT` verdict in the identity log and apply the journal's reading rule.
  A completed review command can still report a failed gate.
- **Determinism:** runs repeat exactly on this machine at `threads` 2. A change claimed to leave the default path
  identical is checked step by step at `threads` 1 and 2. The current speed checks use `precheck-speed/ident.py`
  and `compare.py` for grid 48, seed 7, 70 steps at both thread counts, plus grid 217, seed 9999, 60 steps at two.
- **Pre-checks:** a new rule that accumulates state gets one full-length run (250 Myr) on an unused seed before its
  sweep (see STATE for the next unused seed and update it there). Run its control beside it. It is a seventh read, never pooled.

## Keeping the notes (every pass)

- **Journal:** a new file `docs/planet-layer/journal/NN_YYYY-MM-DD_pass-KK.md` (non-pass entries get a short slug),
  with a one-line row in `journal/README.md`. Write in plain sentences; name measures in words, not codes. Never edit
  an old entry; correct it in a later one.
- **STATE.md:** rewrite it so it is true after the pass. Hard limit ~120 lines: target, current model in a few lines,
  scorecard (about a dozen lines, with the sweep it comes from), what is running, open problems in order. History
  belongs in the journal.
- **decisions.md:** one row per adopted / rejected / kept setting or fix. Past ~35 KB, move the oldest rows unchanged to
  a new `decisions-archive-<period>.md`.
- Audit and project map: update them when values, scripts or `.cmd` files change. A probe that becomes a standing
  measure moves into `planet_reviews` with a test and a `run_sweep.REVIEWS` entry.
- **Git:** code, tests, docs, the notes, the sweep `.cmd` files and the probe scripts in
  `outputs/planet-calibration/precheck-*/` are tracked; data, runs, arrays and printouts are not (`.gitignore`). At the
  end of a pass Claude commits code and notes together in one commit (a subject of a few words, such as "Rift area by
  the plates' opened area"; the reasoning lives in the journal). Then push it to `origin main` (user, 26 Nov: every commit is pushed). The
  repo is public, so before pushing check that the commit holds only tracked kinds of file (no data, runs, arrays or
  secrets); if a push fails, say so to the user rather than forcing it.
- Recommend a new session when length becomes a detriment rather than an advantage.
