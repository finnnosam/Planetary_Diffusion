"""Transport detached slab material with the velocity of the unscaled mantle solution."""
import numpy as np

from planet_tectonics import mantle_flow as mf

YEAR = 31557600.


def _response(k, degree):
    """Radial speed and horizontal potential per unit load, in m/s per kg/m².

    Match the four Stokes variables across each short radial interval. This
    avoids subtracting two large propagated solutions at high degree. At a
    density sheet only r*sigma_rr/eta0 jumps, so velocity is single valued.
    """
    partial = k.interface_load is not None
    source = np.append(k.r, k.transition) if partial else k.r
    radii = np.unique(np.r_[k.c, k.tops, source])
    idx = np.searchsorted(radii, source)
    size = 4*len(radii)
    a = np.eye(size)
    b = np.zeros((size, len(source)))
    # At the core impose zero radial velocity and zero shear, leaving
    # two equations for the same conditions on the surface.
    a[1] = a[-4]
    a[2] = a[-1]
    for i, (lo, hi) in enumerate(zip(radii, radii[1:])):
        eta = k.eta[np.searchsorted(k.tops, hi)]/mf.ETA0
        j = 4*i
        a[j+4:j+8, j:j+4] = -mf.propagator_eig(degree, eta, np.log(hi/lo))
    b[4*idx+2, np.arange(len(source))] = source*mf.G/mf.ETA0
    state = np.linalg.solve(a, b).reshape(-1, 4, len(source))
    velocity = state[idx[:len(k.r)], :2]
    if partial:
        velocity = velocity[:, :, :-1]+velocity[:, :, -1:]*k.interface_load[degree]
    return velocity


class Interior:
    """Velocity at load shells using the same degree, viscosity and 660 response as FlowKernels."""

    def __init__(self, kernels):
        k = self.k = kernels
        self.degree = mf.alm_l(k.lmax)
        self.response = np.zeros((k.lmax+1, len(k.r), 2, len(k.r)))
        for l in range(1, k.lmax+1):
            self.response[l] = _response(k, l)

    def coefficients(self, loads):
        """Return (layer, radial/horizontal, alm) in m/yr. The mean cannot drive flow."""
        v = np.zeros((len(self.k.r), 2, len(self.degree)), complex)
        for l in range(1, self.k.lmax+1):
            use = self.degree == l
            v[:, :, use] = self.response[l] @ loads[:, use]
        return v*YEAR

    def velocity(self, coeff, pos, depth, cut):
        """Outward radial velocity and 3-D tangent velocity at parcel locations.

        Gather from the same shell as SlabRecord.layer_loads deposits into.
        This makes sum(mass * factor * radial speed) the exact discrete
        work pairing, including the self response of a loaded shell.
        """
        layer = np.minimum(((depth-cut)//mf.LAYER_M).astype(np.int64), len(self.k.r)-1)
        radial = np.empty(len(pos))
        tangent = np.empty_like(pos, dtype=float)
        loc = mf.fields.node_loc(pos)
        for j in np.unique(layer):
            take = np.flatnonzero(layer == j)
            points = loc[take]
            radial[take] = mf._synthesis(coeff[j, 0], self.k.lmax, points, 1)
            tangent[take] = mf._gradient(coeff[j, 1], self.k.lmax, points, 1)
        return radial, tangent

    def advance(self, record, cut, factor, dt, arrival):
        """Advance attached material first, then advect for each parcel's free time."""
        r = record
        if r.released is None:
            r.released = r.z >= mf.Z_660_M
        years = r._descend(dt, self.k.a, arrival, ~r.released)
        r.released |= r.z >= mf.Z_660_M
        remaining = np.where(r.released, years, 0.)
        # New material may be confirmed several Myr after burial. Subcycle
        # that elapsed time too, without moving older parcels an extra step.
        while (remaining > 0.).any():
            take = np.flatnonzero(remaining > 0.)
            loads = r.layer_loads(cut, len(self.k.r), self.k.a, self.k.lmax, factor=factor)
            coeff = self.coefficients(loads)
            u, v = self.velocity(coeff, r.pos[take], r.z[take], cut)
            step = np.minimum(remaining[take], 1.e6)
            # Exponential map on the sphere. Inward motion increases depth.
            arc = v*(step/(self.k.a-r.z[take]))[:, None]
            angle = np.linalg.norm(arc, axis=1)[:, None]
            r.pos[take] = np.cos(angle)*r.pos[take]+np.sinc(angle/np.pi)*arc
            r.z[take] -= step*u
            remaining[take] -= step
            out = r.released & ((r.z < cut) | (r.z >= mf.Z_EXIT_M))
            if out.any():
                r._exit(out)
                remaining = remaining[~out]
