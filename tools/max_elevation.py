"""Highest finished elevation per run (the 'no towers' veto, journal 86).

  python tools\\max_elevation.py <sweep folder or combination folder> [--limit 8850]

Earth's highest summit is 8,849 m; on the n = 217 graph ETOPO's highest node mean is 5,747 m, so a node above the
limit is a column no Earth process holds (the no-flow arm of sweep-20261101-191306 reached 12-20 km on every seed).
New runs include all steps. Older summaries have only the snapshots.
Print the date and coverage for each seed and the verdict per combination.
"""
import argparse
import json
from pathlib import Path

import numpy as np


def _series(stats):
    """Return a complete time series, or None for summaries predating the peak field."""
    key = 'max_elevation_m'
    rows = stats.get('series', [])
    if key not in stats.get('present', {}) and not any(key in row for row in rows):
        return None
    dt = float(stats['params_effective']['dt_myr'])
    years = float(stats['years'])
    if not np.isfinite(dt) or dt <= 0 or not np.isfinite(years) or years < 0:
        raise ValueError('Invalid duration or time step')
    if len(rows) != round(years/dt)+1:
        raise ValueError('Incomplete elevation history')
    out = {}
    for i, row in enumerate(rows):
        if key not in row or 'time_myr' not in row:
            raise ValueError(f'Incomplete elevation history at step {i}')
        t, m = float(row['time_myr']), float(row[key])
        if not np.isfinite(m) or t in out or not np.isclose(t, i*dt-years, atol=1.e-7, rtol=0.):
            raise ValueError(f'Invalid elevation history at step {i}')
        out[t] = m
    present = stats.get('present')
    if present is not None and (present.get(key), present.get('time_myr')) != (m, t):
        raise ValueError('Present elevation disagrees with the last step')
    return out


def _read(seed_dir):
    seed_dir = Path(seed_dir)
    path = seed_dir/'stats.json'
    history = _series(json.loads(path.read_text())) if path.exists() else None
    saved = {}
    for f in (seed_dir/'snapshots').glob('t*.npz'):
        if f.name.endswith('-plates.npz'):
            continue  # legacy plate tables are separate from the world map
        with np.load(f) as data:
            z, t = data['elevation_m'], float(data['time_myr'])
            if not z.size or not np.isfinite(z).all() or not np.isfinite(t) or t in saved:
                raise ValueError(f'Invalid elevation snapshot {f}')
            saved[t] = float(z.max())
        if history is not None and history.get(t) != saved[t]:
            raise ValueError(f'Elevation history disagrees with {f}')
    if not saved:
        raise ValueError(f'No elevation snapshots in {seed_dir}')
    readings = saved if history is None else history
    source = 'snapshots only' if history is None else 'states'
    # Match the original snapshot scan, which chose the latest tied date.
    peak = max((m, t) for t, m in readings.items())
    return peak, f'{len(readings)} {source}'


def run_max(seed_dir):
    return _read(seed_dir)[0]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('folder')
    ap.add_argument('--limit', type=float, default=8850.)
    a = ap.parse_args(argv)
    if not np.isfinite(a.limit):
        ap.error('Use a finite limit')
    seeds = sorted(p for p in Path(a.folder).rglob('seed*')
                   if (p/'snapshots').is_dir() or (p/'stats.json').is_file())
    if not seeds:
        ap.error('No seed snapshots found')
    combos = {}
    for s in seeds:
        combos.setdefault(s.parent.name, []).append(s)
    for c, ss in combos.items():
        res = [(s.name, *_read(s)) for s in ss]
        ok = all(peak[0] <= a.limit for _, peak, _ in res)
        print(f"{c}: " + '; '.join(f"{n} {m:,.2f} m at {t:+g} Myr ({source})" for n, (m, t), source in res)
              + f" -> {'passes' if ok else 'FAILS'} (limit {a.limit:,g} m)")


if __name__ == '__main__':
    main()
