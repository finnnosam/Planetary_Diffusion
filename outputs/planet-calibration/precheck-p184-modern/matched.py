"""Exploratory read of nearly exact height fits and common highland elevations."""
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from predict import OUT, REF
from score import matches, metrics, PRIMARY


def main():
    g = CubeSphere(217)
    with np.load(OUT/'predictions.npz') as data, np.load(OUT/'columns.npz') as extra:
        pred = {**data, **extra}
    keep = pred['land'].copy()
    for arm in ('random', 'zero', 'ocean'):
        dz = pred[arm+'_elevation']-pred['z']
        good = np.abs(dz) <= 10
        keep &= good
        print(arm, 'land area fraction within 10 m', np.average(good[pred['land']], weights=g.area[pred['land']]))
    with np.load(REF/'moho-independent-n217.npz') as obs:
        groups = dict(matches(g, dict(pred, land=keep), obs))
    for name in PRIMARY:
        group = groups[name]
        for band in (group['z'] > 0, group['z'] <= 500, group['z'] > 2000):
            if band.sum() < 3:
                continue
            print(name, 'n', band.sum(), 'observed / random / zero / ocean. Bias, MAE')
            for arm in ('random', 'zero', 'ocean'):
                r = metrics(group, arm, band)
                print('   ', arm, '%.2f %+.2f %.2f' % (r['observed'], r['bias'], r['mae']))
    # Last three columns are sensitivity checks, outside the common-height screen.
    fields = ['z', 'h', 'random', 'zero', 'ocean', 'thermal', 'sediment', 'both']
    assert np.array_equal(groups['sam_pts']['cell'], groups['sam_pts_local']['cell'])
    points = compare(groups, fields, 'sam_pts', 'sam_pts_local')
    grid = compare(groups, fields, 'sam_grid', 'sam_grid_sea')
    if points and grid:
        draw(points, grid)


def compare(groups, fields, south, alternate):
    print(south, 'South minus North', fields + [alternate])
    rows, counts, bands = [], [], []
    for lo in range(2000, 6000, 250):
        means, ns = [], []
        for name in ('usgs_na', south):
            group = groups[name]
            mask = (group['z'] > lo) & (group['z'] <= lo+250)
            if mask.sum() < 5:
                break
            ns.append(mask.sum())
            means.append([np.average(group[f][mask], weights=group['weight'][mask]) for f in fields])
            local = groups[alternate] if name == south else group
            means[-1].append(np.average(local['h'][mask], weights=group['weight'][mask]))
        else:
            counts.append(min(ns))
            bands.append((lo, *ns))
            rows.append(np.subtract(means[1], means[0]))
            print('North, South (alternate datum last)', np.round(means, 2))
            print(lo, ns, rows[-1].round(2))
    if rows:
        mean = np.average(rows, axis=0, weights=counts)
        print('Common-bin contrast', mean.round(2))
        return dict(zip(fields+['alternate'], mean)), bands


def draw(points, grid):
    import matplotlib as mpl
    mpl.use('Agg')
    import matplotlib.pyplot as plt

    ink, muted = '#142f43', '#536878'
    fig = plt.figure(figsize=(12, 6.1), facecolor='#fcfbf7')
    fig.text(.04, .90, 'At similar elevations, which region has thicker crust?', size=20,
             weight='bold', color=ink)
    fig.text(.04, .84, 'South America minus North America   /   Mean thickness difference in km, matched by elevation',
             size=12, color=muted)
    rows = [('h', 'Seismic estimate'), ('random', 'Random mantle'), ('zero', 'Zero dynamic support'),
            ('ocean', 'Ocean estimate'), ('thermal', 'Mapped thermal thickness'), ('both', 'Mapped thermal + sediment')]
    for i, ((scores, bands), title) in enumerate([
            (points, 'South American stations'), (grid, 'South American grid')]):
        lo, north, south = np.array(bands).T
        subtitle = f'{lo.min():,}–{lo.max()+250:,} m   ·   {south.sum()} South, {north.sum()} North'
        ax = fig.add_axes([.26+.37*i, .215, .325, .50], facecolor='none')
        ax.set_title(title, loc='left', size=13, color=ink, weight='bold', pad=26)
        ax.text(0, 1.034, subtitle, transform=ax.transAxes, size=10.5, color=muted)
        ax.set(xlim=(-12, 14), ylim=(-.5, 5.5), xticks=[-10, -5, 0, 5, 10], yticks=[])
        ax.tick_params(length=0, colors=muted, pad=6)
        ax.spines[:].set_visible(False)
        ax.axvline(0, color=muted, lw=1)
        for j, (key, label) in enumerate(rows):
            y, v = 5-j, scores[key]
            if i == 0:
                ax.text(-12.8, y, label, ha='right', va='center', color=ink, size=11, weight='bold' if j == 0 else 'normal')
            ax.barh(y, v, height=.48, color=ink if j == 0 else ('#147a78' if v > 0 else '#bf5f38'))
            ax.text(v+np.sign(v)*.35, y, f'{v:+.1f}', ha='left' if v > 0 else 'right', va='center', size=11, color=ink)
    fig.text(.04, .103, 'Negative values put thicker crust in North America. Positive values put it in South America.',
             color=ink, size=11, weight='bold')
    fig.text(.04, .055, 'Counts are occupied one-degree cells. The grid uses depths as supplied. The two comparisons share source data.',
             size=10.5, color=muted)
    fig.savefig(OUT/'highlands.png', dpi=130)
    plt.close(fig)


if __name__ == '__main__':
    main()
