"""Apply the same pass 49 sampling and separate the Africa frame rotation."""
from base273 import OUT, DATA, np, TIMES, save, sys
import pygplates as pg
from trenches import run
from scripts.historical_start import reconstruction
import zipfile
import hashlib


def align(name,rot,times):
    current,_ = reconstruction()
    other = pg.RotationModel(str(rot))
    rows = []
    with np.load(OUT/f'{name}.npz') as f:
        data = dict(f)
    for t in times:
        j = data['t']==t
        assert j.any()
        def tie(plate):
            a,b = [v.get_rotation(float(t),plate,use_identity_for_missing_plate_ids=False)
                   for v in (current,other)]
            assert a is not None and b is not None
            return a*b.get_inverse()
        anchor = tie(701)
        mat = np.column_stack([(anchor*pg.PointOnSphere(*x)).to_xyz() for x in np.eye(3)])
        np.testing.assert_allclose(mat.T@mat,np.eye(3),atol=1.e-12)
        for k in ('xyz','n_over'):
            data[k][j] = data[k][j]@mat.T
        def deg(r):
            return abs(np.degrees(r.get_euler_pole_and_angle()[1]))
        rows.append(dict(t=t,angle=deg(anchor),**{str(k):deg(tie(k)*anchor.get_inverse())
                                                  for k in (101,201,301,501,801)}))
    save(OUT/f'{name}-frame.csv',rows)
    np.savez_compressed(OUT/f'{name}-aligned.npz',**data)


if __name__=='__main__':
    times = TIMES
    if 'seton' in sys.argv:
        name = 'S12'
        times = TIMES[:-1]  # 200 Ma would require the 201 -> 200 Ma stage
        path = OUT/'Seton_etal_2012_ESR.zip'
        assert hashlib.md5(path.read_bytes()).hexdigest()=='e838274238ae5e4570902896727ccd6e'
        rot,topo = OUT/'Seton.rot',OUT/'Seton.gpml'
        with zipfile.ZipFile(path) as z:
            rot.write_bytes(z.read('Rotations/Seton_etal_ESR2012_2012.1.rot'))
            topo.write_bytes(z.read('Topologies/Seton_etal_ESR2012_PP_2012.1.gpml'))
    else:
        root = DATA/'Muller2022'
        name = 'M22'
        rot = root/'optimisation/1000_0_rotfile_MantleOpt.rot'
        topo = root/'Topologies/250-0_plate_bounds.gpml'
    if 'annual' in sys.argv:
        times = (TIMES[:-1,None]+np.arange(-2,3)).ravel()
        name += '-annual'
    run(str(rot),str(topo),times,OUT/f'{name}.npz',strict=True)
    align(name,rot,times)
