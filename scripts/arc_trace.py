"""Optional paired solves at actual island-arc conversions, before erosion."""
import numpy as np


class ArcTrace:
    def __init__(self):
        self.rows = []

    @staticmethod
    def _surface(sim, thick, arc):
        z, _, level = sim.surface(thick)
        return z[arc]+(level or 0.), (level or 0.)

    def before(self, sim, thick, arc):
        self.z, self.sea = self._surface(sim, thick, arc)

    def after(self, sim, thick, arc):
        end, _ = self._surface(sim, thick, arc)
        load = sim.world.get('arc_load')
        reset = end
        if load is not None:
            saved = load[arc]
            try:
                load[arc] = 0.
                reset, _ = self._surface(sim, thick, arc)
            finally:
                load[arc] = saved
        self.rows.append(dict(time=sim.t, start=(self.z-self.sea).tolist(),
                              delta=(end-self.z).tolist(), reset=(reset-self.z).tolist(),
                              area=sim.g.area[arc].tolist()))

    def deposit(self, dsed, arc):
        self.rows[-1]['sediment'] = dsed[arc].tolist()
