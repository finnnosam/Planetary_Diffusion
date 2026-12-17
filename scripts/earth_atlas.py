"""Build a portable Earth-only viewer from the original PALEOMAP grids."""
import base64
import json
from pathlib import Path
import re

import numpy as np

from scripts.earth_history import COLORS, CUTS, DATA, LINK, OUTPUTS, code, read_earth, weights


def frames():
    files = {}
    for path in DATA.glob('Scotese_Wright_2018*/*/*.nc'):
        match = re.fullmatch(r'Map[\d.]+_PALEOMAP_1deg_(.+)_([\d.]+)Ma\.nc', path.name)
        if not match:
            raise ValueError(f'Unrecognized PALEOMAP grid {path.name}')
        period, age = match.groups()
        period = period.replace('_', ' ').replace('LatePermian', 'Late Permian')
        period = period.replace('EarlyMiddleCarboniferous', 'Early Middle Carboniferous')
        if float(age) in files:
            raise ValueError(f'Duplicate age {age} Ma')
        files[float(age)] = (age, period)
    expected = set(range(0, 541, 5)) - {385, 390} | {385.2, 390.5}
    if files.keys() != expected:
        raise ValueError(f'Unexpected dates in the 2018 archive: {sorted(expected ^ files.keys())}')

    for age, (label, period) in sorted(files.items(), reverse=True):
        z = read_earth(label)
        if z.min() < -32767 or z.max() > 32767:
            raise ValueError(f'Invalid heights at {label} Ma')
        area = np.broadcast_to(weights(len(z)), z.shape)
        land = 100 * area[z > 0].sum() / area.sum()
        # Round the readout to metres without changing any elevation band or shoreline.
        metres = np.rint(z)
        for cut in CUTS:
            metres[(z > cut) & (metres == cut)] = cut + 1
        np.testing.assert_array_equal(code(z), code(metres))
        yield dict(age=age, period=period, land=round(float(land), 2),
                   grid=base64.b64encode(metres.astype('<i2').tobytes()).decode('ascii'))


def main():
    atlas = dict(frames=list(frames()), palette=COLORS, cuts=CUTS)
    template = Path(__file__).with_suffix('.html').read_text(encoding='utf8')
    out = OUTPUTS/'earth-atlas'/'index.html'
    out.parent.mkdir(exist_ok=True, parents=True)
    page = template.replace('@@SOURCE@@', LINK).replace('@@ATLAS@@', json.dumps(atlas, allow_nan=False))
    out.write_text(page, encoding='utf8')
    print(f'{len(atlas["frames"])} maps in {out}')


if __name__ == '__main__':
    main()
