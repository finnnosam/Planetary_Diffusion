"""Check new branches with actual generated top-boundary events."""
from base271 import OUT, save, np
from generated270 import CubeSphere, capture
from start271 import run


if __name__=='__main__':
    rows = []
    g = CubeSphere(24)
    for seed in range(1001,1007):
        d = capture(g,seed,30)
        for case in ('basal','limited','reservoir','twice'):
            # Compress the spin-up test to two additional copies of this
            # generated 30 Myr sequence. No Earth masks or locations.
            cycles = 3 if case=='twice' else 1
            supply = {k:np.concatenate([v+30*i if k=='burial' else v for i in range(cycles)])
                      for k,v in d.items()}
            log = run(str(seed),case,32,data=supply,years=30*cycles)
            rows.append(dict(seed=seed,case=case,added=log[-1]['added'],
                peak=max(r.get('combined',r['peak']) for r in log),
                flux=max(r['defect'] for r in log),error=max(r['error'] for r in log)))
    save(OUT/'generated.csv',rows)
