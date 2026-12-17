"""A whole sweep under one progress line: the tests, the runs, the reviews (sixty-eighth pass, journal 90; the user
asked on 7 Nov for elapsed against predicted time, overall and step percentages and plain 'run k done' lines).

  python -m scripts.run_sweep --name rift-area --grid "rift_area=plates,world" --control rift_area-plates

See "Plate sweep workflow" in CLAUDE.md for the borrowed-control command and current references.

Steps: 1 tests (pytest, the planet-layer subset PLANET_TESTS unless --tests is given; its printout in
outputs/planet-calibration/<name>-pytest.txt and <sweep>/reviews/pytest.txt; a failure stops here and prints it);
2 sweep (scripts.sweep_plates with --grid / --seeds / --rule / --save-every / --workers); 3 reviews (REVIEWS, each
into <sweep>/reviews/<review>.txt, and .json where it writes one). Reviews use the completed sweep's paths and
run on two workers by default, with exit codes in <sweep>/reviews/status.json. The console shows one line, redrawn
in place:

  [#########-----------]  45% | 0:27:10 of ~1:00:20 | 2/3 sweep: 9 of 24 runs done, 8 running [41%]

and a line per finished run or review. The prediction comes from outputs/planet-calibration/timings.jsonl (every
step's, run's and review's time, written as they finish; scripts.progress), so it follows the machine. At the end
<sweep>/reviews/timings.txt lists each step's predicted and actual time. Exit status 1 if a command fails.
Read the review logs for the check verdicts, including IDENTICAL or DIFFERENT in the identity report.

--borrow-control (the hundredth pass, journal 134; the working rule since then): the control's runs are the
--identity arm's (the previous sweep's adopted arm: runs are deterministic, so re-running it repeats data already on
disk). The control runs only --check-seeds (default the first seed), compared field by field with the reference;
identical, its other seeds are borrowed by hard link where possible and copied otherwise; different, the sweep
runs them itself (scripts.sweep_plates --borrow). The source must cover the requested seeds and match the duration
and save cadence. The reviews read the control as an ordinary arm.
"""
import argparse
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

from planet_grid.paths import OUTPUTS
from scripts import progress as pg

PLANET_TESTS = ('test_shelf', 'test_plates', 'test_contour_lengths', 'test_sphere_graph', 'test_graph_landscape', 'test_coupling',
                'test_boundary_lengths', 'test_erosion_law_check', 'test_crust_reviews', 'test_trench_pairs',
                'test_mantle_flow', 'test_flow_power', 'test_flow_placed', 'test_split_screen', 'test_flow_reference', 'test_save_cadence', 'test_lithosphere', 'test_dyn_measured',
                'test_margin_wedge', 'test_collision_spread', 'test_breakup_match', 'test_start_breakup',
                'test_init_site', 'test_progress', 'test_rift_speed', 'test_rift_line', 'test_rift_traction', 'test_pelagic', 'test_deep_crust',
                'test_collision_lithosphere', 'test_lith_frame', 'test_lt_link', 'test_ocean_depth',
                'test_crust_flow', 'test_sediment_cover', 'test_start_sediment', 'test_backarc',
                'test_water_load', 'test_sediment_rock', 'test_crust_ledger_series', 'test_start_cover', 'test_marine_diffusion',
                'test_borrow_control', 'test_return_transfer', 'test_remap_tent', 'test_rift_area', 'test_return_material', 'test_therm_read',
                'test_geography', 'test_parallel_kernels', 'test_kernel_column', 'test_sea_level_read',
                'test_dock_spread', 'test_ownership', 'test_flow_geotherm', 'test_plate_preview', 'test_arc_load',
                'test_earth_start', 'test_earth_frame', 'test_earth_motion', 'test_max_elevation',
                'test_earth_contacts', 'test_local_contacts', 'test_slab_supply')
# the tests run on TEST_WORKERS pytest-xdist workers, one test at a time each (journal 154: 6 min -> 1.5 min on 8;
# 14 were slower), each worker's parallel kernels on TEST_THREADS threads; without pytest-xdist installed they run in
# one process as before
TEST_WORKERS = 8
TEST_THREADS = 2


def pytest_cmd(tests):
    """The pytest command for the sweep's tests, and its worker count (1 without pytest-xdist)."""
    try:
        import xdist  # noqa: F401
    except ImportError:
        return [sys.executable, '-m', 'pytest', '-q', *tests], 1
    return [sys.executable, '-m', 'pytest', '-q', '-n', str(TEST_WORKERS), '--dist', 'load', *tests], TEST_WORKERS


# (name, module or script, arguments; {SW} sweep folder, {CTL} control folder, {CTLNAME} its name, {REF} identity
# reference, {OUT} the review's json path): as the sweep .cmd files ran them since pass 67
REVIEWS = (
    ('identity', 'tools/compare_runs.py', ['{CTL}', '{REF}']),
    ('max_elevation', 'tools/max_elevation.py', ['{SW}']),
    ('rift_production', 'planet_reviews.rift_production', ['{SW}', '--json', '{OUT}']),
    ('passive_survival', 'planet_reviews.passive_survival', ['{SW}', '--json', '{OUT}']),
    ('coast_budget', 'planet_reviews.coast_budget', ['{SW}', '{CTL}', '--json', '{OUT}']),
    ('coast_profile', 'planet_reviews.coast_profile', ['{SW}', '{CTL}', '--json', '{OUT}']),
    ('plate_pieces_review', 'scripts.plate_pieces_review', ['--sweep', '{SW}', '--control', '{CTLNAME}']),
    ('crust_review', 'scripts.crust_review', ['{SW}']),
    ('crust_budget', 'scripts.crust_budget', ['{SW}']),
    ('elevation_check', 'scripts.elevation_check', ['{SW}']),
    ('margin_width', 'scripts.margin_width', ['{SW}']),
    ('interior_probe', 'scripts.interior_probe', ['{SW}']),
    ('geography', 'planet_reviews.geography', ['{SW}', '--control', '{CTLNAME}', '--json', '{OUT}']),
    ('atlas_terrain', 'planet_reviews.atlas_terrain', ['{SW}', '--json', '{OUT}']),
)


def review_cmd(spec, sw, ctl, ref):
    """The review's command line, or None when it needs a control or an identity reference that was not given."""
    name, mod, args = spec
    if ('{REF}' in args and ref is None) or (ctl is None and ('{CTL}' in args or '{CTLNAME}' in args)):
        return None
    sub = {'{SW}': str(sw), '{CTL}': str(sw/ctl) if ctl else '', '{CTLNAME}': ctl or '', '{REF}': str(ref or ''),
           '{OUT}': str(sw/'reviews'/f'{name}.json')}
    argv = [sub.get(x, x) for x in args]
    head = [sys.executable, str(Path(mod))] if mod.endswith('.py') else [sys.executable, '-u', '-m', mod]
    return head+argv


def run_watched(cmd, out_file, tracker, detail, pred, pytest_progress=False, env=None):
    """Run a command with its output in out_file; the progress line follows its time (or pytest's [ NN%])."""
    t0 = time.time()
    with open(out_file, 'w', encoding='utf-8', errors='replace') as f:
        p = subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT, env=env)
        while p.poll() is None:
            time.sleep(.5)
            frac = None
            if pytest_progress:
                try:
                    txt = Path(out_file).read_text(encoding='utf-8', errors='replace')
                    k = txt.rfind('%]')
                    if k > 0:
                        frac = int(txt[txt.rfind('[', 0, k)+1:k].strip())/100.
                except (OSError, ValueError):
                    pass
            spent = time.time()-t0
            if frac is None:
                frac = min(spent/pred, .99) if pred > 0 else 0.
            tracker.update(frac, detail, left=(spent*(1-frac)/frac if pytest_progress and frac > .1 else None))
    return p.returncode, time.time()-t0


def _run_review(cmd, log, env):
    start = time.perf_counter()
    with log.open('w', encoding='utf-8') as out:
        try:
            rc = subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, env=env).returncode
        except OSError as error:
            print(error, file=out)
            rc = 1
    return rc, time.perf_counter()-start


def run_reviews(todo, rdir, tracker, n_runs, workers, sweep_name):
    """Run independent reviews with a separate log and result for each subprocess."""
    results = {}
    env = {**os.environ}
    env.setdefault('NUMBA_NUM_THREADS', '2')
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = {pool.submit(_run_review, cmd, rdir/f'{name}.txt', env): name for name, cmd in todo}
        while pending:
            done, _ = wait(pending, timeout=.5, return_when=FIRST_COMPLETED)
            for future in done:
                name = pending.pop(future)
                rc, seconds = future.result()
                results[name] = {'exit_code': rc, 'seconds': seconds}
                pg.record('review', name, seconds, runs=n_runs, sweep=sweep_name, workers=workers, exit_code=rc)
                if rc:
                    tracker.log(f'review {name} FAILED ({pg.fmt(seconds)}): see {rdir/(name+".txt")}')
                else:
                    tracker.log(f'review {len(results)} of {len(todo)} done: {name} ({pg.fmt(seconds)})')
            tracker.update(len(results)/len(todo), f'{len(results)} of {len(todo)} reviews done on {workers} workers')
    (rdir/'status.json').write_text(json.dumps(results, indent=2, sort_keys=True)+'\n', encoding='utf-8')
    return [name for name, _ in todo if results[name]['exit_code']]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--name', required=True, help='short sweep name (for the pytest printout and the timing record)')
    ap.add_argument('--grid', action='append', default=[])
    ap.add_argument('--seeds', default='1001,1002,1003,1004,1005,1006')
    ap.add_argument('--years', default='250')
    ap.add_argument('--rule', default='shelf')
    ap.add_argument('--save-every', default='5')
    ap.add_argument('--workers', default=None)
    ap.add_argument('--tests', nargs='*', default=None, help='test files (default: PLANET_TESTS)')
    ap.add_argument('--control', default=None, help="the control arm's folder name")
    ap.add_argument('--identity', default=None, help='folder the control must equal (tools/compare_runs.py)')
    ap.add_argument('--reviews', nargs='*', default=None, help='review names (default: all of REVIEWS that apply)')
    ap.add_argument('--review-workers', type=int, default=2, help='concurrent review commands (default: 2)')
    ap.add_argument('--borrow-control', action='store_true',
                    help="take the control's runs from --identity, re-running only --check-seeds (see above)")
    ap.add_argument('--check-seeds', default=None, help='with --borrow-control: seeds re-run and compared (default: the first)')
    a = ap.parse_args(argv)
    if a.review_workers < 1:
        ap.error('--review-workers must be positive')
    if a.borrow_control and not (a.control and a.identity):
        raise SystemExit('--borrow-control needs --control and --identity')
    from scripts import sweep_plates as spl
    cal = OUTPUTS/'planet-calibration'
    cal.mkdir(parents=True, exist_ok=True)
    tests = a.tests if a.tests is not None else [str(Path('tests')/f'{t}.py') for t in PLANET_TESTS]
    tests = [t for t in tests if Path(t).exists()]
    sweep_argv = ['--rule', a.rule, '--seeds', a.seeds, '--years', a.years, '--save-every', a.save_every]
    for gspec in a.grid:
        sweep_argv += ['--grid', gspec]
    if a.workers:
        sweep_argv += ['--workers', a.workers]
    if a.borrow_control:
        sweep_argv += ['--borrow', f'{a.control}={a.identity}']
        if a.check_seeds:
            sweep_argv += ['--check-seeds', a.check_seeds]
    workers = int(a.workers) if a.workers else max(1, min(8, (__import__('os').cpu_count() or 2)//2))
    n_settings = 1
    for gspec in a.grid:
        n_settings *= len(gspec.split('=', 1)[1].split(','))
    n_seeds = len(a.seeds.split(','))
    n_runs = n_settings*n_seeds                       # runs in the sweep (the reviews read them all)
    n_borrowed = n_seeds-(len(a.check_seeds.split(',')) if a.check_seeds else 1) if a.borrow_control else 0
    reviews = [r for r in REVIEWS if a.reviews is None or r[0] in a.reviews]
    per_run = pg.predict_run(workers, float(a.years))
    tcmd, tworkers = pytest_cmd(tests)
    review_times = [pg.predict('review', r[0], per='runs')*n_runs for r in reviews]
    pred = {'tests': (pg.predict('pytest', workers=tworkers) if tworkers > 1 else pg.predict('pytest')) if tests else 0.,
            'sweep': pg.schedule_left([], n_runs-n_borrowed, per_run, workers),
            'reviews': max(sum(review_times)/a.review_workers, max(review_times, default=0.))}
    tr = pg.Tracker([('tests', pred['tests']), ('sweep', pred['sweep']), ('reviews', pred['reviews'])])
    tr.log(f"{a.name}: {n_runs} runs ({n_settings} settings x {n_seeds} seeds"
           + (f"; {n_borrowed} of the control's borrowed from {a.identity} if its check seed is identical" if n_borrowed else '')
           + f") on {workers} workers; "
           f"predicted ~{pg.fmt(sum(pred.values()))} (tests ~{pg.fmt(pred['tests'])}, runs ~{pg.fmt(pred['sweep'])}, "
           f"reviews ~{pg.fmt(pred['reviews'])})")
    # 1 tests
    tr.start_step()
    ptxt = cal/f'{a.name}-pytest.txt'
    if tests:
        rc, sec = run_watched(tcmd, ptxt, tr, f'{len(tests)} test files' + (f' on {tworkers} workers' if tworkers > 1 else ''),
                              pred['tests'], pytest_progress=True,
                              env={**os.environ, 'NUMBA_NUM_THREADS': str(TEST_THREADS)} if tworkers > 1 else None)
        last = [l for l in ptxt.read_text(encoding='utf-8', errors='replace').splitlines() if l.strip()][-1:]
        if rc != 0:
            tr.finish()
            print(ptxt.read_text(encoding='utf-8', errors='replace'))
            print(f'FAILED: the tests (printout above, also in {ptxt})')
            return 1
        pg.record('pytest', a.name, sec, files=len(tests), workers=tworkers)
        tr.log(f"tests passed: {last[0].strip() if last else ''} ({pg.fmt(sec)})")
    tr.end_step()
    # 2 sweep
    tr.start_step()
    sw = spl.main(sweep_argv, tracker=tr)
    tr.end_step()
    # 3 reviews
    tr.start_step()
    rdir = sw/'reviews'
    rdir.mkdir(exist_ok=True)
    if ptxt.exists():
        shutil.copyfile(ptxt, rdir/'pytest.txt')
    todo = [(r[0], review_cmd(r, sw, a.control, a.identity)) for r in reviews]
    failed = run_reviews([(name, cmd) for name, cmd in todo if cmd is not None], rdir, tr, n_runs, a.review_workers,
                         sw.name)
    tr.end_step()
    pg.record('total', a.name, tr.elapsed(), predicted=tr.predicted_at_start, runs=n_runs, workers=workers, sweep=sw.name)
    (rdir/'timings.txt').write_text('\n'.join(tr.summary())+'\n', encoding='utf-8')
    tr.finish(f"Done in {pg.fmt(tr.elapsed())} (predicted at the start ~{pg.fmt(tr.predicted_at_start)}). "
              f"Reviews in {rdir}" + (f"; FAILED: {', '.join(failed)}" if failed else ''))
    return 1 if failed else 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except BaseException:
        sys.stdout.write('\n')                         # a traceback starts below the progress line
        raise
