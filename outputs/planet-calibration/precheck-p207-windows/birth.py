"""Trace individual retirement and direct moves through the Australian plate birth."""
import argparse
import json

import numpy as np
from planet_grid.fields import nearest_nodes
from scripts.earth_windows import CACHE, OUT, ROOT, Driven, forced, water
from scripts.earth_event_atlas import save


def inventory(sim):
    a = sim.g.area/1e9
    q = np.zeros((2, 3))
    for p in sim.plates:
        for t, c in enumerate((~p.cont, p.cont)):
            sel = p.mask & c
            area = a[sel]
            q[t] += [area.sum()*1e3, area@p.thick[sel], area@p.sed[sel]]
    return q


def row(q, what):
    return dict(stage=what, **{k+'_'+v: q[i,j] for i,k in enumerate(('ocean','land'))
                                for j,v in enumerate(('km2','km3','sed_km3'))})


class Audit(Driven):
    def merge(self, big, small):
        lookup = {p.id:k for k,p in self.old_hosts.items()}
        before = inventory(self)
        src = small.mask
        for status, m in [('ocean', src & ~small.cont), ('land', src & small.cont)]:
            a = self.g.area[m]/1e9
            self.incoming.append(dict(name=status, source=int(lookup[small.id]), into=int(lookup[big.id]),
                                      area=a.sum()*1e3, crust=a@small.thick[m], sediment=a@small.sed[m],
                                      buried=a[small.under[m]>0]@small.thick[m & (small.under>0)]))
        super().merge(big, small)
        self.welds.append((f'{lookup[small.id]} to {lookup[big.id]}', inventory(self)-before))

    def _on_host_move(self, src, old, dst, new):
        if src is self.old_hosts[701]:
            self.pairs.append((dst.id, old.copy(), new.copy()))

    def step(self):
        self.reassigned = inventory(self)
        self.moved_values = {p.id: (p.thick.copy(), p.sed.copy(), p.Q.copy()) for p in self.plates
                             if p.id in {k for k, *_ in self.pairs}}
        super().step()


def measure(sim, hosts, t, name):
    g = sim.g
    pid = 801 if t==200 else 201
    pl = hosts[701]
    labels, _, _ = forced.load_stage(ROOT/'stages', t, g)
    old = np.flatnonzero(pl.mask & pl.cont & (pl.under == 0))
    world = nearest_nodes(g, g.xyz[old]@pl.Q.T)
    eligible = old[(sim.owner[world] == pl.id) & (labels[world] == pid)]
    before = inventory(sim)
    thick, sed = pl.thick.copy(), pl.sed.copy()
    sim.__class__ = Audit
    sim.welds, sim.pairs, sim.incoming, sim.old_hosts = [], [], [], hosts
    if name == 'retain':
        sim.parent_frame = 'retain'
    if name == 'ocean':
        sim.separate_grids = True
    if name == 'both':
        sim.parent_frame = 'retain'
        sim.separate_grids = True
    new, info = forced.drive(sim, hosts, ROOT/'stages', t)
    water(sim)
    dst = new[pid]
    arm = OUT/f'birth-{t}-{name}'
    arm.mkdir(exist_ok=False)
    data = [row(before, 'departure')]+[row(delta, label) for label,delta in sim.welds]
    change = sim.reassigned-before
    direct = change-sum((v for _,v in sim.welds), start=np.zeros_like(change))
    data.extend([row(direct, 'direct'), row(change,'total'), row(inventory(sim)-sim.reassigned,'physical step')])
    save(arm/'budget.csv',data)
    if sim.incoming:
        save(arm/'welds.csv',sim.incoming)
    a, b = [np.concatenate(x) for x in zip(*[(x,y) for key,x,y in sim.pairs if key == dst.id])]
    m = np.isin(a, eligible)
    a,b = a[m],b[m]
    after, cover, frame = sim.moved_values[dst.id]
    aa, ab = g.area[a], g.area[b]
    print(name, 'eligible/moved',len(eligible),len(a), 'area change km2', (ab-aa).sum()/1e6,
          'crust change m', np.average(after[b]-thick[a],weights=aa),
          'mae', np.average(abs(after[b]-thick[a]),weights=aa),
          'km3 residuals', (ab@after[b]-aa@thick[a])/1e9, (ab@cover[b]-aa@sed[a])/1e9)
    print(name,data[-3:-1],flush=True)
    np.savez_compressed(arm/'donors.npz', eligible=eligible+pl.id*g.size, old=a+pl.id*g.size,
                        new=b+dst.id*g.size, t0=thick[a], t1=after[b], s0=sed[a], s1=cover[b],
                        hidden=dst.under[b], live=dst.mask[b], frame=frame, Q=dst.Q)
    (arm/'stats.json').write_text(json.dumps(info))
    st=sim.state()
    np.savez_compressed(arm/'map.npz', z=st['elevation_m'], c=st['continental'], sea=st['sea_level_m'])
    if name=='control':
        hist = (ROOT/'forced/history.jsonl').read_text().splitlines()
        from scripts.earth_windows import check_frame
        check_frame(ROOT, st, json.loads(hist[251-t]), sim, info)
        sky = inventory(sim)
        def match(s, h, state):
            if s.t==1-t:
                for key in state:
                    np.testing.assert_array_equal(st[key],state[key],err_msg=key)
                np.testing.assert_array_equal(sky,inventory(s))
        forced.verify(ROOT,'forced',t,t-2,observe=match,restart_folder=CACHE)
        (arm/'verified.txt').write_text(forced._identity(ROOT))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('age',type=int,choices=[200,145])
    p.add_argument('arms',nargs='+', choices=['control','retain','ocean','both'])
    opts=p.parse_args()
    for arm in opts.arms:
        if arm!='control' and (OUT/f'birth-{opts.age}-control/verified.txt').read_text()!=forced._identity(ROOT):
            raise ValueError('Verify control')
        sim,hosts=forced.resume(ROOT,opts.age,CACHE)
        measure(sim,hosts,opts.age,arm)
        del sim, hosts
