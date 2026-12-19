"""One full period of translation, stationary conduction and generated replays."""
from base272 import SCHEMES, OUT, PRIOR, np, patch, partial, volume270, save, read
import generated270, wall271


def translate():
    rows = []
    for n in (64,128,256):
        p = (np.arange(n)+.5)/n
        volume = np.ones((1,1,1))
        q = (np.zeros((2,1,n)),np.zeros((1,1,n)),np.ones((1,1,n)))
        for name,initial in [('smooth',.5+.5*np.cos(2*np.pi*p)),('step',((p>.25)&(p<.75))*1.)]:
            for cfl in (.1,.4):
                for j,scheme in enumerate(SCHEMES):
                    c = initial.copy()[None,None,:]
                    steps = round(n/cfl)
                    for _ in range(steps):
                        volume270.transport(c,volume,q,cfl,scheme=j)
                        assert c.min()>=-1.e-12 and c.max()<=1+1.e-12
                    np.testing.assert_allclose(c.sum(),initial.sum(),rtol=1.e-12)
                    rows.append(dict(n=n,field=name,cfl=cfl,scheme=scheme,
                                     mae=np.mean(abs(c-initial)),peak=np.max(abs(c-initial))))
    save(OUT/'translation.csv',rows)


def wall():
    rows = []
    for n in (52,104,208,416,832):
        wall271.cells(n,rows)
    wall271.markers(rows)
    save(OUT/'wall.csv',rows)
    assert read(OUT/'wall.csv')==read(PRIOR/'wall.csv')


if __name__=='__main__':
    translate()
    wall()
    op = partial(volume270.transport,scheme=SCHEMES.index('superbee'))
    with patch.object(volume270,'transport',op),patch.object(generated270,'OUT',OUT):
        generated270.main()
