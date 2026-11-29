"""Pass 116 Part B (rule.md): a long run read per 100 Myr for drift, crust survival and self-made old lithosphere, plus
maps at chosen elapsed times. Usage (repo root):
  python read_long.py <seed folder> [--maps 250,500,750,1000] [--png out.png]
Elapsed time is measured from the run's first snapshot. Reads the snapshots (every 10 Myr) and stats.json's series."""
import json
import sys
from pathlib import Path

import numpy as np

from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.crust_review import run_params
from planet_tectonics import lithosphere as lt


def main():
    d = Path(sys.argv[1])
    maps = [float(x) for x in sys.argv[sys.argv.index('--maps')+1].split(',')] if '--maps' in sys.argv else []
    png = sys.argv[sys.argv.index('--png')+1] if '--png' in sys.argv else None
    g = CubeSphere(217)
    a = g.area
    p = run_params(d)
    st = json.loads((d/'stats.json').read_text())
    S = {round(r['time_myr']): r for r in st['series']}
    t0 = min(S)
    snaps = {round(float(f.name[1:-4])): f for f in (d/'snapshots').glob('t*.npz') if not f.name.endswith('-plates.npz')}
    if (d/'t+0000.0.npz').exists():
        snaps[0] = d/'t+0000.0.npz'
    print(f'{d}: start {t0} Myr, {len(snaps)} snapshots')
    print('elapsed | plates | cont. area | crystalline e9 km3 | cont. sediment e9 | land % | sea on datum m | mean L km | '
          'area formed in run | lith. reset in run | of it older than 500 Myr | L self-made / inherited km | max node m')
    for t in sorted(snaps):
        el = t-t0
        if el % 100 and t != 0:
            continue
        with np.load(snaps[t]) as z:
            c = z['continental'].astype(bool)
            ca = z['crust_age_myr'].astype(float)
            la = z['lithosphere_age_myr'].astype(float)
            sl = float(z['sea_level_m'])
            land = float(a[z['elevation_m'] > 0].sum()/a.sum())
            zmax = float(z['elevation_m'].max()+sl)
        L = lt.thickness_km(np.nan_to_num(la), p)
        A = a[c].sum()
        made = c & (ca < el-1e-6)
        reset = c & np.isfinite(la) & (la < el-1e-6)
        old = reset & (la > 500.)
        r = S.get(t, {})
        Ls = float((L*a)[reset].sum()/max(a[reset].sum(), 1.))
        Li = float((L*a)[c & ~reset].sum()/max(a[c & ~reset].sum(), 1.))
        print(f'{el:6.0f} | {r.get("plates", "-")} | {A/a.sum():.3f} | {r.get("continental_volume_km3", np.nan)/1e9:.3f} | '
              f'{r.get("continental_sediment_km3", np.nan)/1e9:.3f} | {100*land:.1f} | {r.get("sea_level_on_datum_m", sl):.0f} | '
              f'{float((L*a)[c].sum()/A):.1f} | {a[made].sum()/A:.3f} | {a[reset].sum()/A:.3f} | {a[old].sum()/A:.3f} | '
              f'{Ls:.1f} / {Li:.1f} | {zmax:,.0f}')
    if maps and png:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from planet_reviews.elevation_shading import CMAP, NORM, legend
        idx = fields.equirect_nodes(g, 360)
        fig, axs = plt.subplots(len(maps), 1, figsize=(11, 5.4*len(maps)))
        for ax, el in zip(np.atleast_1d(axs), maps):
            t = round(t0+el)
            with np.load(snaps[t]) as z:
                e = z['elevation_m'].astype(float)
            ax.imshow(CMAP(NORM(e[idx]))[..., :3], extent=(-180, 180, -90, 90), interpolation='nearest')
            ax.set_title(f'{d.parent.name} seed {d.name[4:]}: elapsed {el:.0f} Myr (land {100*a[e > 0].sum()/a.sum():.1f}%)',
                         fontsize=10)
            ax.set_xticks([]); ax.set_yticks([])
        legend(fig, axs)
        fig.savefig(png, dpi=110, bbox_inches='tight')
        print('maps:', png)


if __name__ == '__main__':
    main()
