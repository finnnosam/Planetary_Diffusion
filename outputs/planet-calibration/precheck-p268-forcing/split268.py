"""Change advection only, leaving heat, release and diffusion on the original clock."""
import numpy as np


def split(case):
    if case=='coupled':
        return coupled
    assert case in ('path','refresh')
    def advance(g,x,p,z,step,reload):
        # A new release has only the tail of the interval to move in.
        # Delayed catch-up batches are capped at one Myr by the parent runner.
        early = step>.5
        if not early.any():
            return g.advect(x,p,z,step)
        p[early],z[early] = g.advect(x,p[early],z[early],step[early]-.5)
        if case=='refresh':
            x = reload(p,z)
        return g.advect(x,p,z,np.minimum(step,.5))
    return advance


def coupled(g,x,p,z,step,reload):
    from stream267 import volume,turn,C,R
    dt = step*1.e6
    s = volume(R-z)
    u,v = g.velocity(g.coefficients(x),p,s)
    sm = s+.5*dt*u
    assert sm.min()>0.
    pm = turn(p,.5*dt[:,None]*v)
    mid = reload(pm,R-np.cbrt(C**3+3*sm))
    u,v = g.velocity(g.coefficients(mid),pm,sm)
    v -= (pm+p)*(((v*p).sum(1)/(1+(pm*p).sum(1)))[:,None])
    assert (s+dt*u).min()>0.
    return turn(p,dt[:,None]*v),R-np.cbrt(C**3+3*(s+dt*u))
