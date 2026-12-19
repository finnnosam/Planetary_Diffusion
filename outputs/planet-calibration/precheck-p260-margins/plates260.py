"""Power of reconstructed plate motions at increasing angular resolution."""
from membrane260 import Shell,K,scale,margin,np,UNIT,R,mf,ducc0
from run260 import OUT,Path
from resolution259 import projection,points,forced,CubeSphere,ROOT
from scripts import plate_checkpoint
from audit259 import save,project


def generated(age):
    folder = Path(__file__).resolve().parents[1]/'precheck-p243-local'
    return plate_checkpoint.restore(folder/f'before-{age}.npz',217,1001,2)


def velocity(s,limit):
    g = s.g
    omega = np.full((max(pl.id for pl in s.plates)+1,3),np.nan)
    for pl in s.plates:
        omega[pl.id] = pl.omega(R)
    v = np.cross(omega[s.owner],g.xyz)*R/31557600.
    loc = mf.fields.node_loc(g.xyz)
    a = np.array([(v*b).sum(1) for b in mf._tangent_basis(loc)])
    x = ducc0.sht.experimental.adjoint_synthesis_general(
        map=a*(g.area/R**2),spin=1,lmax=limit,loc=loc,epsilon=1.e-10,nthreads=1)
    d = mf.alm_l(limit)
    u = x/np.sqrt(np.maximum(1,d*(d+1)))
    np.testing.assert_allclose(u[:,d<=31],project(g,v),atol=1.e-19)
    return u


def main():
    g = CubeSphere(217)
    layer = Shell(383,512)
    d,q = layer.d,layer.q
    drag = layer.drag('open')
    pts,normal = points()
    rows = []
    for name,age in [('earth',1),('earth',112),('generated',45),('generated',44)]:
        if name=='earth':
            labels,_,_ = forced.load_stage(ROOT/'stages',age,g)
            v = projection(g,age,layer.l)
        else:
            world = generated(age)
            labels = world.owner
            v = velocity(world,layer.l)
        dist = margin(g,labels,layer.n)
        for sigma in (0.,50.,100.):
            filtered = v*np.exp(-.5*np.maximum(q-2.,0.)*(sigma*1000/R)**2)
            for l in [24,31,63,95,191,255,319,383]:
                u = filtered*(d<=l)
                speed = np.sqrt(layer.dot(u,q*u)/(4*np.pi))*UNIT
                body = scale*layer.dot(u,drag*u)
                div,shear = layer.strain(u)
                cost = layer.area*scale*K*(3*div[0]**2+(shear**2).sum(0))
                np.testing.assert_allclose(cost.sum(),scale*layer.dot(u,layer.diag*u),rtol=1.e-9)
                closure = ''
                if age==112:
                    vec = mf.gradient(u[0],layer.l,pts)+np.cross(pts,mf.gradient(u[1],layer.l,pts))
                    closure = -np.diff((vec*normal).sum(1))[0]*UNIT
                rows.append(dict(name=name,age=age,sigma=sigma,degree=l,speed=speed,
                                 closure=closure,mantle=body,uniform=cost.sum(),
                                 **{'w'+str(width):cost[dist>=width/2].sum() for width in (100,200,400)}))
        print(rows[-1],flush=True)
    save(OUT/'plates.csv',rows)


if __name__=='__main__':
    main()
