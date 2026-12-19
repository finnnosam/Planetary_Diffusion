"""Release the prescribed velocity at the endpoint. Balance basal and membrane traction."""
from membrane260 import np,Shell,margin,scale,K,solve,basis,R,G,D,UNIT,mf
from plates260 import ROOT,forced,CubeSphere,generated
from compare260 import OUT,data,cases,base,L,CODES,evaluate,budget,save,score


def run(name,r,x,z,law,dist,l,width):
    layer = Shell(l,len(dist))
    low = layer.d<=31
    free = np.zeros((2,len(layer.d)),complex)
    for i,op in enumerate(basis(tuple(r),'continuation'),1):
        m = D==i
        a = solve(op,x[:,m],z[m],law,None)
        free[0,layer.d==i] = op['v']@a
    weight = K if width==0 else K*(dist>=width/2)
    u,m,power,count,res = layer.respond(free,law,weight)
    speed = np.sqrt(layer.dot(u,u*layer.q)/(4*np.pi))*UNIT
    y,w = evaluate(r,x[None],z[None],law,u[None,:,low],'continuation')
    part = budget(w,0,1,31)
    # Higher degrees have no body source and only absorb plate work.
    high = scale*layer.dot(u,layer.drag(law)*u*(~low))
    defect = abs(part['lid']+power+high)/power
    assert defect<1.e-6
    # Surface tension gives inward traction trace(N)/R on the sphere.
    mass = m[low]*(D>0)
    y[0,0] += mass*4*np.pi*mf.GRAV_CONST*R/(G*(2*D+1))
    y[0,1] += mass/3300.
    result = score(y[0]) if law!='open' else {}
    row = dict(name=name,law=law,degree=l,n=len(dist),width=width,iterations=count,
               error=res,closure=defect,speed=speed,body=part['body'],phase=part['phase'],
               membrane=power,interior=part['diss'],high=high,**result)
    print(name,law,l,width,count,speed,power,result.get('chambat_VR',''),flush=True)
    return row


def main():
    g = CubeSphere(217)
    grid = base.Thermal(48,1,L)
    labels,_,_ = forced.load_stage(ROOT/'stages',1,g)
    rows = []
    for n in (256,384):
        dist = margin(g,labels,n)
        for code in CODES:
            for p,k,file in cases(code):
                if k not in ('partial','base') or p!='continuation':
                    continue
                with np.load(file) as f:
                    _,z,law = data(grid,f,k)
                    x = f['x'][0]
                tests = [(31,0),(31,200),(63,200),(95,200),(159,200),(159,400)] if n==256 else [(159,200)]
                for l,width in tests:
                    rows.append(run(code,grid.r,x,z[0],law,dist,l,width))
    for age in (45,44):
        s = generated(age)
        f = s.mantle.flow
        x = f.record.layer_loads(f.z_cut,len(f.radii),R,31,f.nthreads,f.factor)
        dist = margin(g,s.owner,256)
        for l,width in [(31,0),(31,200),(95,200),(159,200)]:
            rows.append(run('seed'+str(age),f.radii,x,np.zeros(len(D)),'open',dist,l,width))
    save(OUT/'coupled.csv',[dict.fromkeys(rows[0],'')|row for row in rows])


if __name__=='__main__':
    main()
