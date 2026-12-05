"""Pass 139: the docked arc crust's largest single-node gains per arm and seed, from each run's stats.json dock_stats
(output only since pass 139), and journal 196's docking measures against the control (the first arm given).
  python outputs/planet-calibration/precheck-p139-dock/dock_stats.py <control arm> <arm> [<arm> ...]"""
import sys, json
from pathlib import Path
arms = [Path(a) for a in sys.argv[1:]]
tot = {}
for arm in arms:
    worst, over20, over10 = 0., 0, 0
    rows = []
    for sd in sorted(arm.glob('seed*')):
        st = json.loads((sd/'stats.json').read_text()); ds = st.get('dock_stats') or st.get('present', {}).get('dock_stats')
        if not ds:
            rows.append(f"{sd.name} no dock_stats"); continue
        worst = max(worst, ds['max_gain_m']); over20 += ds['node_steps_over_20km']; over10 += ds['node_steps_over_10km']
        rows.append(f"{sd.name} largest {ds['max_gain_m']/1e3:.1f} km (step from {ds['max_gain_step_from_myr']} Myr), "
                    f"node-steps > 20 km {ds['node_steps_over_20km']}, > 10 km {ds['node_steps_over_10km']}, docking steps {ds['steps']}")
    tot[arm.name] = (worst, over20)
    print(arm.name); print('  '+'\n  '.join(rows))
    print(f"  over the seeds: largest {worst/1e3:.1f} km, node-steps > 20 km {over20}, > 10 km {over10}")
c = arms[0].name
for a in arms[1:]:
    w, o = tot[a.name]; wc, oc = tot[c]
    ok = w <= wc and o <= oc
    print(f"{a.name} against {c}: largest {w/1e3:.1f} <= {wc/1e3:.1f} km {w <= wc}; node-steps > 20 km {o} <= {oc} {o <= oc}"
          f" -> {'passes' if ok else 'FAILS'}")
