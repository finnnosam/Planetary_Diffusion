"""Verify all recorded changing-plate transfers using the pre-transfer continental inventories."""
from concurrent.futures import ProcessPoolExecutor
from unittest.mock import patch

import numpy as np

from close import CORRECTED
from scripts import earth_forced as driver


def verify_interval(interval):
    start, stop = interval
    transfer = driver.transfer
    records = []

    def audited(sim, hosts, labels, vectors):
        assert sim.carry_unread and sim.complete_host_search
        before = np.array([sim.continental_volume(), sim.continental_sediment_volume()])
        assert (before > 0.).all()
        new, stats = transfer(sim, hosts, labels, vectors)
        delta = np.array([stats['crust_delta_km3'], stats['sediment_delta_km3']])*1.e9
        errors = abs(delta)/before
        assert np.all(errors < 1.e-6), (sim.t, before, delta)
        records.append((-int(sim.t), *errors, stats['unread_carried']))
        return new, stats

    with patch.object(driver, 'transfer', audited):
        driver.verify(CORRECTED, 'forced', start, stop)
    assert [r[0] for r in records] == list(range(start, stop, -1))
    print(start, stop, 'max relative error', np.max(records, axis=0)[1:3], flush=True)
    return records


def main():
    # Each interval starts at a checkpoint of this same observed trajectory.
    ages = [240, 130, 85, 51, 10, 0]
    with ProcessPoolExecutor(max_workers=2) as pool:
        records = [r for block in pool.map(verify_interval, zip(ages, ages[1:])) for r in block]
    assert [r[0] for r in records] == list(range(240, 0, -1))
    assert [(r[0], r[-1]) for r in records if r[-1]] == [(3, 2)]
    for col, name in [(1, 'crust'), (2, 'sediment')]:
        worst = max(records, key=lambda r: r[col])
        print(name, 'worst', worst[col], 'departing', worst[0], 'Ma')


if __name__ == '__main__':
    main()
