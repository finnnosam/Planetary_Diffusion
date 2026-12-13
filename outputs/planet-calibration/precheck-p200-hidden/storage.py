"""Measure the absolute errors and input scales when the relative storage check fails."""
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np

import layers
from layers import NAMES
import paired


def inspect(root, folder, age, stop, mode):
    original = layers.check_plan
    counts = np.zeros(len(NAMES))
    worst = np.zeros(len(NAMES))

    def observed(pl, dest, cap, mass, revised, old, stats, *, update):
        answer = original(pl, dest, cap, mass, revised, old, stats, update=update)
        if answer['error'] <= 1.e-6:
            return answer
        got = np.column_stack([getattr(pl, name)[dest] for name in NAMES])
        delta = (got.astype(float)-old)*cap[:, None]
        target = revised if update else mass
        unit = stats['volume_km3']*1.e9/mass[:, 0].sum()
        diffs = np.abs(delta.sum(0)-mass.sum(0))
        for col in np.flatnonzero(diffs > 1.e-6*mass.sum(0)):
            q = int(np.argmax(np.abs(delta[:, col]-target[:, col])))
            counts[col] += 1
            worst[col] = max(worst[col], diffs[col]*unit)
            spacing = np.spacing(got[q, col])
            print('storage', age, mode, stats['src'], stats['dst'], NAMES[col], dest[q],
                  'input m³, error m³', mass[:, col].sum()*unit, diffs[col]*unit,
                  'start m, added m, stored increment m, spacing m',
                  old[q, col], target[q, col]/cap[q], got[q, col]-old[q, col], spacing,
                  'half spacing covers error', abs(target[q, col]-delta[q, col]) <= .5*spacing*cap[q], flush=True)
        return answer

    with patch.object(layers, 'check_plan', observed):
        result = paired.path(root, folder, mode, age, stop)
    print('failures and max m³ differences', NAMES, counts, worst)
    return result


if __name__ == '__main__':
    inspect(Path(sys.argv[1]), sys.argv[2], 130, 128, sys.argv[3])
