"""Run and compare paired 250 Myr Earth simulations. Use --report to rebuild the offline atlas."""
import argparse
import base64
from datetime import datetime
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import readings, reduce_grid
from scripts.earth_drift import AGES, snapshot
from scripts.earth_frame import add_frame_flag, atlas_path, comparison_maps
from scripts.earth_history import COLORS, LINK, code, encode, model_maps, projection, read_earth, statistics
from scripts.earth_mantle import add_prior_flags
from scripts.earth_relief import add_coast_flag
from scripts.plate_origins import FIELDS

LABELS = ('Reconstructed Earth', 'Free motion', 'Prescribed motion')
METRICS = ('land_pct', 'median_m', 'above_1km_pct_land', 'dry_step_m', 'enclosed')


def compare_errors(rows, *, first, names):
    dates = [t for t in AGES if t <= first and t % 10 == 0]
    errors = [{k: float(np.mean([abs(rows[t][arm][k]-rows[t][0][k]) for t in dates]))
               for k in METRICS} for arm in (1, 2)]
    a, b = errors
    wins = [k for k in METRICS if b[k] < a[k]]
    return dict(zip(names, errors, strict=True), lower=wins, dates=dates)


def score(rows):
    result = compare_errors(rows, first=240, names=('free', 'prescribed'))
    a, b = result['free']['median_m'], result['prescribed']['median_m']
    result['improved'] = len(result['lower']) >= 3 and b < a and b <= .8*a
    return result


def integrity(rows):
    if [r['t'] for r in rows] != list(range(-250, 1)):
        raise ValueError('Expected a complete 250 Myr trajectory')
    if not np.isfinite([(r['peak'], r['minimum']) for r in rows]).all():
        raise ValueError('Nonfinite elevation or crust thickness')
    peak = max(r['peak'] for r in rows)
    thinnest = min(rows, key=lambda r: r['minimum'])
    minimum = thinnest['minimum']
    if minimum < 0:
        raise ValueError('Negative thickness')
    result = dict(peak_m=peak, min_m=minimum, warning=peak > 8850 or minimum == 0,
                  minimum_ma=-thinnest['t'], thin_ma=[-r['t'] for r in rows if 0 < r['minimum'] < 1.],
                  zero_ma=[-r['t'] for r in rows if r['minimum'] == 0],
                  final=rows[-1], initial=rows[0])
    transient = [r for r in rows if 'before_erosion' in r]
    if transient:
        extreme = max(transient, key=lambda r: r['before_erosion']['peak_m'])
        result['before_erosion'] = dict(age_ma=-extreme['t'], **extreme['before_erosion'])
    return result


def coverage(rows):
    stages = rows[11:]
    searches = {r.get('complete_host_search', False) for r in stages}
    if len(searches) != 1:
        raise ValueError('Inconsistent prescribed host search')
    stats = dict(complete_host_search=searches.pop())
    assignment = {r.get('network_rule', 'nearest') for r in stages}
    if len(assignment) != 1 or ('network_rule' in rows[0] and rows[0]['network_rule'] not in assignment):
        raise ValueError('Inconsistent prescribed network rule')
    stats['network_rule'] = assignment.pop()
    carries = {'unread_carried' in r for r in stages}
    if len(carries) != 1:
        raise ValueError('Inconsistent prescribed handling of unread continental material')
    if carries.pop():
        stats['unread_carried'] = sum(r['unread_carried'] for r in stages)
    domains = {r.get('advect_domains', False) for r in stages}
    if len(domains) != 1:
        raise ValueError('Inconsistent prescribed motion domains')
    for key, label in [('retain_continents', 'retirement'), ('conserve_refills', 'refill')]:
        rules = {r.get(key, False) for r in stages}
        if len(rules) != 1:
            raise ValueError(f'Inconsistent continental {label} rule')
        stats[key] = rules.pop()
    rules = {r.get('crossing_rule', 'domain') for r in stages}
    if len(rules) != 1:
        raise ValueError('Inconsistent prescribed crossing rule')
    rule = rules.pop()
    if rule != 'domain':
        stats['crossing_rule'] = rule
    contacts = {r.get('contact_rule', 'raster') for r in stages}
    if len(contacts) != 1:
        raise ValueError('Inconsistent prescribed contact rule')
    if 'raster' not in contacts:
        stats['contact_rule'] = contacts.pop()
    keys = ('approximate_pct', 'network_pct', 'missing_pct', 'mismatch_pct', 'transfer_km2')
    if stats['network_rule'] == 'persist':
        keys += ('network_changed_km2',)
    if domains.pop():
        keys += ('material_diff_pct',)
    if any('remnant_grids' in r for r in stages):
        keys += ('remnant_grids', 'remnant_km2')
    for key in keys:
        # The first retirement that preserves a parent frame can happen mid-run.
        x = [r.get(key, 0) if key.startswith('remnant_') else r[key] for r in stages]
        stats[key] = dict(mean=float(np.mean(x)), maximum=max(x), peak_departure_ma=240-int(np.argmax(x)))
    for key in ('crust_delta_km3', 'sediment_delta_km3'):
        x = [abs(r[key]) for r in stages]
        if not np.isfinite(x).all():
            raise ValueError(f'Nonfinite prescribed transfer at {key}')
        i = int(np.argmax(x))
        stats[key] = dict(max_abs=x[i], sum_abs=sum(x), signed_peak=stages[i][key],
                          peak_departure_ma=240-i if x[i] else None)
    stats['missing_network_samples'] = sum(r['network_missing'] for r in stages)
    valid = [r for r in stages if r['network_error_km_myr'] is not None]
    if valid:
        stats['network_error_km_myr'] = float(np.average([r['network_error_km_myr'] for r in valid],
                                                        weights=[r['network_pct'] for r in valid]))
    return stats


def submerged(path, index, area):
    """Report the native area fraction. Highlight majority-submerged 1° pixels."""
    with np.load(path) as d:
        cont = d['continental'].astype(bool)
        wet = cont & (d['elevation_m'] <= 0)
    mask = reduce_grid(wet[index], 4) > .5
    return (base64.b64encode(np.packbits(mask).tobytes()).decode('ascii'),
            float(100*area[wet].sum()/area[cont].sum()))


def compare(root, forced_folder='forced'):
    """Report a sibling replay separately so its atlas leaves the original comparison intact."""
    if not forced_folder or Path(forced_folder).name != forced_folder or forced_folder == '..':
        raise ValueError('Choose one prescribed subdirectory name')
    out = root/('comparison' if forced_folder == 'forced' else 'comparison-'+forced_folder)
    arm, forced = root/'historical', root/forced_folder
    info = json.loads((arm/'seed0/history.json').read_text())
    free = info['series']
    rows = [json.loads(s) for s in (forced/'history.jsonl').read_text().splitlines()]
    checks = dict(free=integrity(free), prescribed=integrity(rows))
    if info['perturbation'] != 0 or 'relief' not in info:
        raise ValueError('Expected unperturbed, conditioned Earth Start')
    if info['changes'] != rows[0].get('changes', {}):
        raise ValueError('Free and prescribed runs have different parameter changes')
    if info.get('params_effective') != rows[0].get('params_effective'):
        raise ValueError('Free and prescribed runs have different effective parameters')
    with np.load(snapshot(arm, 0, 250)) as a, np.load(forced/'250.npz') as b:
        for key in FIELDS:
            np.testing.assert_array_equal(a[key], b[key], err_msg=key)
    for i in (0, 1):
        for key, value in free[i].items():
            if value != rows[i][key]:
                raise ValueError(f'Different first steps at {key}')
    graph = CubeSphere(217)
    index = equirect_nodes(graph, 720)
    prescribed = []
    thin = {}
    for age in AGES:
        with np.load(forced/f'{age:03d}.npz') as d:
            z = d['elevation_m']
            if d['time_myr'] != -age or not np.isfinite(z).all():
                raise ValueError(f'Invalid prescribed map at {age} Ma')
            select = d['crust_thickness_m'] < 1.
            if select.any():
                thin[age] = dict(nodes=int(select.sum()), highest_m=float(z[select].max()))
            prescribed.append(reduce_grid(z[index], 4))
    checks['prescribed']['under_one_m'] = thin
    maps = [np.stack([read_earth(t) for t in AGES]), model_maps(arm, 0, index), np.stack(prescribed)]
    highlights, fractions = [], []
    for t in AGES:
        masks, pct = zip(*(submerged(path, index, graph.area)
                           for path in (snapshot(arm, 0, t), forced/f'{t:03d}.npz')))
        highlights.append(masks)
        fractions.append(pct)
    terrain, scores = terrain_scores(maps, score)
    result = dict(labels=LABELS, forced_folder=forced_folder, changes=info['changes'],
                  relief_frame=info['relief'].get('frame'),
                  params_effective=info.get('params_effective'),
                  inherited_slabs=info.get('inherited_slabs', False), slabs_only=info.get('slabs_only', False),
                  mean_start=info.get('mean_start', False),
                  coast_fit=info.get('coast_fit'), integrity=checks, coverage=coverage(rows), terrain=terrain, scores=scores,
                  submerged_pct_continent=dict(zip(AGES, fractions)), turnover=[statistics(z) for z in maps])
    write_report(out, result, maps, highlights)


def terrain_scores(maps, evaluate):
    terrain, scores = {}, {}
    for scale in (1, 3):
        scaled = maps if scale == 1 else [reduce_grid(z, scale) for z in maps]
        terrain[scale] = {t: [readings(z[i]) for z in scaled] for i, t in enumerate(AGES)}
        scores[scale] = {kind: evaluate({t: [r[kind] for r in group] for t, group in terrain[scale].items()})
                         for kind in ('raw', 'marine')}
    return terrain, scores


def write_report(out, result, maps, highlights, *, support=False):
    checks = result['integrity']
    terrain, scores = result['terrain'], result['scores']
    fractions = [result['submerged_pct_continent'][t] for t in AGES]
    out.mkdir(exist_ok=True)
    (out/'metrics.json').write_text(json.dumps(result, indent=2, allow_nan=False))
    data = dict(labels=result['labels'], ages=AGES, palette=COLORS, grids=[[encode(z) for z in seq] for seq in maps],
                readings=[[r['raw'] for r in terrain[1][t]] for t in AGES], checks=checks,
                highlights=highlights, fractions=fractions, inherited=result['inherited_slabs'],
                coverage=result['coverage'], score=scores[1]['raw'], support=support,
                slabs_only=result.get('slabs_only', False), mean_start=result.get('mean_start', False),
                slab_flow_only=bool(result.get('params_effective')) and 'dyn_rule' not in result['params_effective'],
                coast_fit=result.get('coast_fit'), relief_frame=result.get('relief_frame'), changes=result.get('changes', {}))
    try:
        atlas_path('africa')
        data['aligned'] = [dict(map=encode(z), angle=a) for z, a in comparison_maps(AGES, maps[0])]
    except (FileNotFoundError, ModuleNotFoundError):
        # Rebuilding a legacy report need not require the additional atlas or pygplates.
        data['aligned'] = None
    page = Path(__file__).with_suffix('.html').read_text(encoding='utf-8')
    payload = json.dumps(data, allow_nan=False).replace('<', '\\u003c')
    (out/'index.html').write_text(page.replace('@@SOURCE@@', LINK).replace('@@DATA@@', payload),
                                 encoding='utf-8')
    poster(out, maps, result['labels'], support)
    print(out/'index.html', scores[1]['raw'])


def poster(out, maps, labels=LABELS, support=False):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    ink, paper = '#17344b', '#f7f5ee'
    mask, i, j = projection(400)
    palette = matplotlib.colors.to_rgba_array(COLORS)
    fig = plt.figure(figsize=(16, 13), facecolor=paper)
    if support:
        title = 'How much does the background mantle change the land?'
        note = ('Both simulations follow reconstructed plates and inherit slabs. The middle column adds a '
                'changing random field. Each crust is inferred at 250 Ma.')
    else:
        title = 'How much does plate motion explain?'
        note = ('Both simulations start with the same crust at 250 Ma. Only the right column follows '
                'reconstructed rotations after the first step.')
    fig.text(.035, .947, title, fontsize=23, color=ink, weight='bold')
    fig.text(.035, .912, note, fontsize=12, color=ink)
    for col, name in enumerate(labels):
        x = .082+.303*col
        fig.text(x+.142, .864, name, color=ink, weight='bold', fontsize=15, ha='center')
        for row, age in enumerate((250, 210, 100, 0) if support else (250, 170, 100, 0)):
            bottom = .67-.19*row
            ax = fig.add_axes([x, bottom, .284, .178])
            ax.axis('off')
            image = np.zeros((*mask.shape, 4))
            image[mask] = palette[code(maps[col][AGES.index(age)][i, j])]
            ax.imshow(image, interpolation='nearest')
            if not col:
                fig.text(.073, bottom+.089, f'{age} Ma' if age else 'Today', fontsize=13,
                         ha='right', va='center', color=ink, weight='bold')
    bands = ['≤ −4 km', '−4 to −2', '−2 to −0.2', 'Shelf', '0–200 m', '200–500', '0.5–1 km', '1–2', '2–4', '>4 km']
    fig.legend(handles=[Patch(color=c, label=k) for c, k in zip(COLORS, bands)], loc='center',
               bbox_to_anchor=(.52, .065), ncol=len(bands), handlelength=1, columnspacing=1, fontsize=11,
               frameon=False, labelcolor=ink)
    fig.text(.5, .026, 'PALEOMAP · Scotese & Wright (2018) · CC BY 4.0 · Regridded to 1°   /   '
             'Müller et al. (2019) · Rigid approximation   /   Geographic frames may differ',
             fontsize=10, color=ink, ha='center')
    fig.savefig(out/'comparison.png', dpi=115)
    plt.close(fig)


def motion_parameters(arm):
    """Match both trajectories, leaving standalone Earth Start and generated planets unchanged."""
    from scripts.earth_start import parameters
    changes = parameters(arm) if arm is not None else {}
    changes.setdefault('flow_power', 'physical')
    if changes['flow_power'] == 'physical':
        changes.setdefault('mantle_interface', 'partial')
    return changes


def main():
    from scripts.earth_forced import checkpoint_ages, NETWORK_RULES, CONTACT_RULES, resolve_domains, resolve_contacts

    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--out', type=Path)
    mode.add_argument('--report', type=Path)
    parser.add_argument('--forced-folder', help='With --report, read a named sibling replay into its own atlas')
    parser.add_argument('--arm', help='Override both trajectories (default flow_power=physical,mantle_interface=partial)')
    add_prior_flags(parser)
    parser.add_argument('--checkpoints', nargs='+', type=int, default=[], metavar='MA',
                        help='Save optional prescribed restarts at these ages (240 to 1 Ma)')
    parser.add_argument('--workers', type=int, default=5, help='Parallel reconstruction workers')
    parser.add_argument('--network-rule', choices=NETWORK_RULES,
                        help='Prescribed motion only. Use persistent velocity assignment (default) or nearest rigid motion')
    add_coast_flag(parser)
    add_frame_flag(parser)
    parser.add_argument('--advect-domains', action=argparse.BooleanOptionalAction,
                        help='Transport motion domains independently (default for physical partial flow)')
    parser.add_argument('--crossing-rule', choices=('domain', 'material', 'burial', 'incoming'),
                        help='Incoming uses measured ocean area and checks beneath overriding continents')
    parser.add_argument('--contact-rule', choices=CONTACT_RULES,
                        help='Trench, transform, both (geometry), add ongoing burial (continuity), or also resolve ties (junction)')
    retirement = parser.add_mutually_exclusive_group()
    retirement.add_argument('--weld-continents', action='store_true',
                            help='Reproduce the earlier forced welds on continental retirement')
    retirement.add_argument('--separate-grids', action='store_true',
                            help='Experimental. Keep extra material grids on all retirements')
    args = parser.parse_args()
    if args.report:
        if (args.slabs or args.checkpoints or args.separate_grids or args.weld_continents
                or args.advect_domains is not None or args.reconcile_coasts
                or args.relief_frame or args.crossing_rule or args.network_rule or args.contact_rule
                or args.arm is not None):
            parser.error('Cannot change simulation options or save checkpoints in an existing report')
        compare(args.report, args.forced_folder or 'forced')
        return
    if args.forced_folder is not None:
        parser.error('--forced-folder requires --report')
    if args.relief_frame and args.reconcile_coasts:
        parser.error('Relief registration needs the original crust mask')
    root = args.out or OUTPUTS/datetime.now().strftime('earth-motion-%Y%m%d-%H%M%S-%f')
    if root.exists() or args.workers < 1:
        parser.error('Use a new output directory and at least one worker')
    py = [sys.executable, '-u', '-m']
    try:
        ages = checkpoint_ages(args.checkpoints)
    except ValueError as exc:
        parser.error(str(exc))
    try:
        changes = motion_parameters(args.arm)
    except ValueError as exc:
        parser.error(str(exc))
    options = ['--arm', ','.join(f'{k}={v}' for k, v in changes.items())]
    if args.slabs:
        options.extend(['--slabs', args.slabs])
    if args.reconcile_coasts:
        options.extend(['--reconcile-coasts', args.reconcile_coasts])
    if args.relief_frame:
        options.extend(['--relief-frame', args.relief_frame])
    domains = resolve_domains(changes, args.advect_domains)
    if args.crossing_rule and (not domains or changes['flow_power'] != 'physical'):
        parser.error('--crossing-rule requires advected domains and physical slab supply')
    if args.contact_rule not in (None, 'raster'):
        try:
            crossing = args.crossing_rule
            if crossing is None and changes.get('claim_rule') == 'nearest':
                crossing = 'material'
            resolve_contacts(changes, domains, not (args.weld_continents or args.separate_grids),
                             crossing, args.contact_rule)
        except ValueError as exc:
            parser.error(str(exc))
    with subprocess.Popen([*py, 'scripts.earth_start', '--out', root, *options]) as free:
        while free.poll() is None and not (root/'initial.json').exists():
            time.sleep(1)
        if free.poll():
            raise RuntimeError('Earth Start failed during initialization')
        subprocess.run([*py, 'scripts.earth_stages', root/'stages', '--workers', str(args.workers)], check=True)
        extra = ['--checkpoints', *map(str, ages)] if ages else []
        if args.network_rule:
            extra.extend(['--network-rule', args.network_rule])
        if args.separate_grids:
            extra.append('--separate-grids')
        if args.weld_continents:
            extra.append('--weld-continents')
        if args.advect_domains is not None:
            extra.append('--advect-domains' if domains else '--no-advect-domains')
        if args.crossing_rule:
            extra.extend(['--crossing-rule', args.crossing_rule])
        if args.contact_rule:
            extra.extend(['--contact-rule', args.contact_rule])
        subprocess.run([*py, 'scripts.earth_forced', root, *extra], check=True)
        if free.wait():
            raise RuntimeError('Free simulation failed')
    compare(root)


if __name__ == '__main__':
    main()
