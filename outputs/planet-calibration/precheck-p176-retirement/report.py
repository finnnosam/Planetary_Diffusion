"""Paired retirement results. Keep the two inherited forks separate from the repaired replay."""
import json
import sys
import numpy as np
from paired import DATA
from scripts.earth_motion import METRICS, read_earth, readings, COLORS, projection, code

DATES = {130: [120, 110], 51: [50, 40], 85: list(range(80, -1, -10))}
INK, PAPER, OLD, NEW = '#193950', '#f8f6ef', '#b44623', '#08776c'


def series(rows, key):
    return np.array([r.get(key, 0) for r in rows])


def summarize(start, mode, rows, terrain):
    control = terrain['earth']
    arm = terrain[mode]
    print(start, mode)
    get = lambda key: series(rows, key)
    print('first peak/cut', round(get('prior_m')[0]), round(get('cut_m')[0]))
    print('local five', round(max(get('local_prior_m')[:5])), round(max(get('local_cut_m')[:5])))
    result = {k: float(max(abs(get(k)))) for k in
              ('prior_m', 'cut_m', 'peak', 'crust_delta_km3', 'sediment_delta_km3', 'remnant_grids', 'remnant_km2')}
    result.update(minimum=float(min(get('minimum'))), mismatch=float(get('mismatch_pct').mean()),
                  peak_age=int(-get('t')[get('prior_m').argmax()]), hidden=float(get('hidden_km2').mean()),
                  erosion=float(get('removal_km3').sum()), deposit=float(get('deposit_km3').sum()),
                  seconds=float(get('seconds').sum()), end_grids=int(get('plates')[-1]))
    print(' '.join(f'{k}={v:.4f}' for k, v in result.items()))
    for kind in ('raw', 'marine'):
        result[kind] = {k: float(np.mean([abs(arm[t][kind][k]-control[t][kind][k]) for t in control]))
                        for k in METRICS}
        print(kind, *np.round(list(result[kind].values()), 3))
    return result


def read(start):
    modes = ['weld', 'material'] if start == 85 else ['weld', 'separate', 'material']
    history, maps = {}, {'earth': {t: read_earth(t) for t in DATES[start]}}
    for mode in modes:
        path = DATA/f'{mode}-{start}'
        rows = list(map(json.loads, (path/'history.jsonl').read_text().splitlines()))
        assert [r['t'] for r in rows] == list(range(1-start, 1 if start == 85 else 21-start))
        history[mode] = rows
        maps[mode] = {}
        for t in DATES[start]:
            with np.load(path/f'{t}.npz') as f:
                maps[mode][t] = f['z']
    terrain = {m: {t: readings(z) for t, z in seq.items()} for m, seq in maps.items()}
    stats = {}
    for mode, rows in history.items():
        r = summarize(start, mode, rows, terrain)
        ratio = series(rows, 'plates')/series(history['weld'], 'plates')
        r['max_ratio'] = float(max(ratio))
        print('max grid ratio', round(max(ratio), 3), 'at', -rows[ratio.argmax()]['t'])
        stats[mode] = r
    if start == 85:
        for mode in maps:
            print('Today', mode, *np.round([terrain[mode][0]['raw'][k] for k in METRICS], 2))
            for kind in ('raw', 'marine'):
                x = [[r[kind]['small_islands'], r[kind]['small_pct_land'], r[kind]['bands_pct_land'][0],
                      r[kind]['bands_pct_land'][4]+r[kind]['bands_pct_land'][5]] for r in terrain[mode].values()]
                print(kind, 'islands, share, low, above 2 km', np.round(x[-1], 2), 'mean', np.round(np.mean(x, axis=0), 2))
    (DATA/f'results-{start}.json').write_text(json.dumps(dict(stats=stats, terrain=terrain), indent=2, allow_nan=False))
    return history, maps


def plot(results):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    fig = plt.figure(figsize=(14, 13.8), facecolor=PAPER)
    def text(x, y, value, size=11, bold=False, color=INK, align='left'):
        fig.text(x, y, value, fontsize=size, color=color, weight='bold' if bold else 'normal', ha=align)

    text(.045, .957, 'When a plate disappears, where does its crust go?', 22, True)
    text(.045, .928, 'Highest point before erosion, km', 13, True)
    text(.53, .928, '●   Weld into successor', 12, True, OLD)
    text(.75, .928, '●   Retain unresolved crust', 12, True, NEW)
    for col, (start, (history, maps)) in enumerate(results.items()):
        x = .055+.316*col
        ax = fig.add_axes([x, .75, .274, .128], facecolor=PAPER)
        for mode, c in [('weld', OLD), ('material', NEW)]:
            rows = history[mode]
            age = -series(rows, 't')
            ax.plot(age, series(rows, 'prior_m')/1000, color=c, lw=1.6, clip_on=False)
        ax.set_xlim(age[0], age[-1])
        ax.set_ylim(0, 100)
        ax.set_xticks([age[0], DATES[start][0 if start == 130 else 1], age[-1]]
                      if start != 85 else [84, 60, 40, 20, 0])
        ax.set_yticks([0, 25, 50, 75, 100])
        ax.spines[:].set_visible(False)
        ax.grid(axis='y', color='#d5d7d0')
        ax.tick_params(length=0, pad=5, colors=INK)
        text(x, .892, f'{start} Ma start   /   '+('Repaired solver' if start == 85 else 'Inherited slabs'), 12, True)
        old, new = (sum(series(history[m], 'removal_km3')) for m in ('weld', 'material'))
        text(x, .704, f'Crystalline erosion   {100*(new/old-1):+.1f}%', 11, True)
        text(x, .685, 'Final grid count   '+ '  →  '.join(str(history[m][-1]['plates']) for m in ('weld', 'material')))
    text(.045, .651, 'Elevation after erosion', 14, True)
    text(.25, .651, 'Each row comes from a separate replay. The horizontal axes above show millions of years ago.')
    mask, i, j = projection(340)
    palette = matplotlib.colors.to_rgba_array(COLORS)
    for col, (m, label) in enumerate([('earth', 'Reconstructed Earth'), ('weld', 'Weld into successor'),
                                      ('material', 'Retain unresolved crust')]):
        x = .082+.302*col
        text(x+.14, .617, label, 13, True, [INK, OLD, NEW][col], 'center')
        for n, (start, (_, maps)) in enumerate(results.items()):
            t = DATES[start][-1]
            y = .463-.172*n
            img = np.zeros((*mask.shape, 4))
            img[mask] = palette[code(maps[m][t][i, j])]
            ax = fig.add_axes([x, y, .28, .145])
            ax.axis('off')
            ax.imshow(img, interpolation='nearest')
            if col == 0:
                text(.075, y+.07, f'{t} Ma' if t else 'Today', 11, True, align='right')
    bands = ['≤ −4 km', '−4 to −2', '−2 to −0.2', 'Shelf', '0–200 m', '200–500', '0.5–1 km', '1–2', '2–4', '>4']
    fig.legend(handles=[Patch(color=c, label=k) for c, k in zip(COLORS, bands)], loc='center',
               bbox_to_anchor=(.52, .08), ncol=len(bands), handlelength=1, columnspacing=1, fontsize=10,
               frameon=False, labelcolor=INK)
    text(.5, .042, 'PALEOMAP  ·  Scotese & Wright (2018)  ·  CC BY 4.0  ·  Regridded to 1° cells     /     Prescribed motion  ·  Müller et al. (2019)', 10, align='center')
    fig.savefig(DATA/'retirement.png', dpi=125)


if __name__ == '__main__':
    results = {a: read(a) for a in (map(int, sys.argv[1:]) if sys.argv[1:] else DATES)}
    if not sys.argv[1:]:
        plot(results)
