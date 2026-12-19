"""Match the fixed-speed parcel record, then change only transported source at the endpoint."""
from run260 import OUT,prev,np,R
from plates260 import generated
from audit259 import D,base,L,evaluate,budget,save,observed
from earth244 import PATHS


def main():
    rows = []
    def report(name,r,x,parcel):
        depth = (R-r)/1000
        ids = np.searchsorted([660.,1000.,1700.],depth)
        pieces = x[None]*(ids[None,:,None]==np.arange(4)[:,None,None])
        np.testing.assert_array_equal(pieces.sum(0),x)
        stack = np.concatenate([x[None],pieces,x-pieces])
        _,w = evaluate(r,stack,np.zeros((len(stack),len(D))),'open',None,'sh08')
        total = budget(w,0,1,24)['body']
        for i,label in enumerate(('total','upper','shallow','middle','deep')):
            sub = pieces[i-1] if i else x
            # Attribute half of every cross term to each source.
            own = budget(w,i,1,24)['body']
            net = (total+own-budget(w,i+4,1,24)['body'])/2 if i else total
            mass = (sub[:,0].real@r**2)*np.sqrt(4*np.pi)/1.e18 if parcel else ''
            row = dict(name=name,region=label,mass=mass,power=own,net=net,
                       low=budget(w,i,1,3)['body'],short=budget(w,i,9,24)['body'],
                       speed=budget(w,i,1,24)['speed'])
            rows.append(row)
            if not i:
                print(row,flush=True)
        np.testing.assert_allclose(sum(t['net'] for t in rows[-4:]),total)
    for age in (45,44):
        f = generated(age).mantle.flow
        x = f.record.layer_loads(f.z_cut,len(f.radii),R,31,f.nthreads,f.factor)
        report('seed'+str(age),f.radii,x,True)
    for tag in ('local','junction','control'):
        with np.load(PATHS[tag]/'loads.npz') as file:
            np.testing.assert_array_equal(file['radii'],f.radii)
            report(tag,f.radii,file['loads'],True)
    grid = base.Thermal(48,1,L)
    for key in ('full','dynamic'):
        with np.load(prev.path('local',key+'-outer')) as file:
            report(key,grid.r,file['x'][0],False)
    for model in ('smean2','s40rts'):
        depth,fast,slow = observed(model)
        report(model,R-depth*1000,fast+slow,False)
    save(OUT/'loads.csv',rows)


if __name__=='__main__':
    main()
