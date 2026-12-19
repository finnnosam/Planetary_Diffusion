"""Reconstruct the older supply once in the Earth Start frame."""
from run261 import OUT,CubeSphere,np
from scripts import earth_mantle as em
import pygplates as pg


def main():
    model = pg.RotationModel(str(em.FILES/'optimisation/1000_0_rotfile_MantleOpt.rot'))
    features = [pg.FeatureCollection(str(p)) for p in sorted((em.FILES/'Topologies').glob('*.gpml'))]
    rot,info = em.frame(model,CubeSphere(217),OUT.parent/'earth-history-173/initial.npz')
    print(info,flush=True)
    assert info['rotated_mask_pct']<info['raw_mask_pct'] and max(info['residual_deg'].values())<2.
    arrays = {}
    for t in range(500,250,-5):
        fields,_ = em.trenches(model,features,t,rot)
        for k,a in zip(('pos','direction','mass','speed'),fields):
            arrays[str(t)+k] = a
    np.savez(OUT/'older.npz',**arrays)


if __name__=='__main__':
    main()
