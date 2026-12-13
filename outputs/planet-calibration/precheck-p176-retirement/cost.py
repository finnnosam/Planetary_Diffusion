"""Inspect stored grids, including material hidden beneath another plate."""
from paired import DATA, ROOT
from scripts.earth_forced import resume


def cost(age):
    sim, _ = resume(ROOT, age, (DATA/'material-85').resolve())
    g = sim.g
    grids = sorted((p for p in sim.plates if p.id in sim.remnants), key=lambda p: p.mask.sum())
    for group in (grids, grids[:len(grids)//2]):
        used = sum(p.mask.sum() for p in group)
        live = sum((p.mask & (p.under == 0)).sum() for p in group)
        buried = sum(not (p.mask & (p.under == 0)).any() for p in group)
        volume = sum((g.area*p.thick*(p.mask & p.cont)).sum() for p in group)
        print(age, len(group), 'empty', sum(not p.mask.any() for p in group), 'buried only', buried,
              'cells', used, 'exposed', live, 'occupancy %', 100*used/(g.size*len(group)),
              'continental km3', round(volume/1e9), 'share %', 100*volume/sim.continental_volume())


if __name__ == '__main__':
    for t in [50, 20]:
        cost(t)
