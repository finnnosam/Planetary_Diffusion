"""Expected thermal support conditional on distance, with and without a deformation history."""
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_landscape.graph_landscape import distance_to
from planet_tectonics.lithosphere import age_of_thickness, start_ages, thickness_km
from scripts.earth_relief import infer_aligned
from forward import ROOT, advance, rms, setup, settled, shift


def main():
    g = CubeSphere(217)
    sim, z, _ = setup(g)
    sim.dyn = np.zeros_like(z)
    c = sim.world['cont']
    p = sim.p
    dist = distance_to(~c, g.nbr, g.dist)[c]
    perm = shift(g.xyz[c])
    with np.load(ROOT/'thermal.npz') as f:
        land = f['land']
        rigid = f['strain'][c] <= 1e-10
    ranks = (np.arange(20)+.5)/20
    age = np.stack([start_ages(dist, np.full(len(dist), v)) for v in ranks], axis=1)
    bins = dict(cooling=thickness_km(age+250., p).mean(axis=1))
    # Place each site and its shifted recipient together on the donor's history.
    inv = np.argsort(perm)
    both = np.concatenate((age, age[inv]), axis=1)
    for start in range(240, -1, -10):
        with np.load(ROOT/f'history-{start:03d}.npz') as f:
            for r in f['change'][::-1]:
                both = advance(both, r, p)
    post = thickness_km(both, p)
    bins['placed'] = post[:, :20].mean(axis=1)
    bins['shifted'] = post[perm, 20:].mean(axis=1)
    np.testing.assert_allclose(bins['placed'][rigid], bins['cooling'][rigid])
    np.testing.assert_allclose(bins['shifted'][rigid[perm]], bins['cooling'][rigid[perm]])
    for name, expected in bins.items():
        sim.world['therm'][c] = sim.t-age_of_thickness(expected, p)
        lab = np.full(g.size, np.nan)
        lab[c] = thickness_km(sim.t-sim.world['therm'][c], p)
        np.testing.assert_allclose(lab[c], expected, atol=1e-4)
        thick, _ = infer_aligned(sim, z)
        elev, sh, _ = settled(sim, thick)
        water = np.maximum(-elev, 0.)@g.area/1e9
        assert abs(water/1.335e9-1) < 1e-6
        err = rms(g, elev-z, land)
        print(name, 'RMS', err, 'water', water, flush=True)
        np.savez_compressed(ROOT/f'mean-{name}.npz', crust=(thick+sh)/1000, thermal=lab,
                            elevation=elev, water=water, rms=err)


if __name__ == '__main__':
    main()
