"""Partial exchange at 660 km on the pass 228 physical trajectory inputs."""
import numpy as np
from fixed230 import OUT
from run228 import run
from planet_tectonics.mantle_flow import MantleFlow, spectrum


def configure(sim):
    assert sim.mantle.flow.record.size==0 and sim.p['flow_power']=='physical'
    sim.p['mantle_interface'] = sim.mantle.p['mantle_interface'] = 'partial'
    sim.mantle.flow = MantleFlow(sim.g,sim.mantle.p)


def diagnostics(sim):
    f = sim.mantle.flow
    r = f.record
    np.testing.assert_allclose(r.total_mass()+r.exited_kg,r.deposited_kg,rtol=1.e-11)
    assert f.target_power is None and np.isfinite(f.h_air).all()
    return dict(rms=float(np.sqrt(spectrum(f.H,f.lmax).sum())),
                supplied=r.deposited_kg,remaining=r.total_mass(),exited=r.exited_kg,
                removed_step=getattr(sim,'slab_supply',{}).get('removed_kg',0.),
                matched_step=getattr(sim,'slab_supply',{}).get('matched_kg',0.))


if __name__=='__main__':
    run('lagged',destination=OUT,configure=configure,diagnostics=diagnostics)
