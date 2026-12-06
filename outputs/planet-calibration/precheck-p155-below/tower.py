"""Pass 155: the highest node of a run's snapshot, its column and its neighbours (journal 214).
  python tower.py <seed dir> <time>"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from pathlib import Path
from planet_grid.sphere_graph import CubeSphere
sd = Path(sys.argv[1]); t = float(sys.argv[2])
z = np.load(sd/'snapshots'/f't{t:+07.1f}.npz')
g = CubeSphere(217)
e = z['elevation_m'] - z['sea_level_m']; T = z['crust_thickness_m']
i = int(np.argmax(z['elevation_m']))
nb = g.nbr[i][g.nbr[i] >= 0]
nb2 = np.unique(np.concatenate([g.nbr[j][g.nbr[j] >= 0] for j in nb]))
print(f"sea level {float(z['sea_level_m']):.0f} m; highest node {i}: elevation {z['elevation_m'][i]:.0f} m, crust {T[i]/1e3:.1f} km, "
      f"sediment {z['sediment_m'][i]:.0f} m, dyn {z['dynamic_topography_m'][i]:.0f} m, plate {z['plate_id'][i]}, cont {z['continental'][i]}, "
      f"orogeny age {z['orogeny_age_myr'][i]:.1f}, lith age {z['lithosphere_age_myr'][i]:.1f}, boundary {z['boundary_type'][i]}, conv {z['convergence_mm_yr'][i]:.1f}")
for j in nb:
    print(f"  nbr {j}: elev {z['elevation_m'][j]:.0f} crust {T[j]/1e3:.1f} km sed {z['sediment_m'][j]:.0f} plate {z['plate_id'][j]} cont {z['continental'][j]}")
print(f"ring-2 elevation median {np.median(z['elevation_m'][nb2]):.0f} max {z['elevation_m'][nb2].max():.0f}; crust median {np.median(T[nb2])/1e3:.1f} max {T[nb2].max()/1e3:.1f} km")
srt = np.sort(z['elevation_m'])[::-1][:10]
print('ten highest', np.round(srt).astype(int).tolist())
print('nodes > 6 km', int((z['elevation_m'] > 6000).sum()), '> 7 km', int((z['elevation_m'] > 7000).sum()))
