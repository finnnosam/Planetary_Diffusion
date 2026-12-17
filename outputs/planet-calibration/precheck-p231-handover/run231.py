"""Full matched trajectory with no forced stacking on continental retirement."""
import sys
from probe231 import OUT, forced
from run228 import run, Record
from run230 import configure as partial, diagnostics
from unittest.mock import patch


ADOPTED = OUT/'shared'


def configure(sim):
    partial(sim)
    sim.retain_continents = True


def shared(sim):
    partial(sim)
    forced.configure_motion(sim)
    assert sim.conserve_refills and sim.retain_continents


def run_history(arm):
    destination,setup = {'retire': (OUT,configure), 'shared': (ADOPTED,shared)}[arm]
    original = Record.merge

    def check(self, big, small):
        assert not (small.cont & small.mask).any()
        return original(self, big, small)

    with patch.object(Record, 'merge', check):
        run('lagged', destination=destination, configure=setup, diagnostics=diagnostics)


if __name__ == '__main__':
    run_history(sys.argv[1])
