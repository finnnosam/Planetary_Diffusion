"""Check prescribed losses, matched Earth sites and the free Earth runs."""
import sys
from unittest.mock import patch

from earth243 import OUT, PREVIOUS, FULL, compare242 as c
from control242 import records


class Files:
    """Reuse the pass 242 site observer and its unmodified control."""

    def __truediv__(self, name):
        return (PREVIOUS if name == 'control' else OUT)/name


def prescribed(arms):
    g = c.CubeSphere(217)
    with patch.object(c, 'OUT', Files()):
        c.contacts(g, *([arms[0]]*3), extra=arms[1:])
    checks, flux = [], []
    e = c.trench()
    for arm in ['control', *arms]:
        path = FULL if arm == 'control' else OUT/arm
        for start, end in [(240, 228), (66, 60), (42, 0)]:
            log = records(path, [250 if arm == 'control' else start])
            rows = [log[t] for t in range(start-1, end-1, -1)]
            checks.append(dict(arm=arm, start=start, end=end, **c.balance(path, rows)))
        data = c.decorate(c.ledger(path, 250 if arm == 'control' else 42, 0), e)
        for region in ('East Asia', 'Andes', 'global'):
            j = data[region] & (data['burial'] >= 8) & (data['burial'] <= 32)
            flux.append(dict(arm=arm, region=region, **c.stats(data, j)))
    c.save(OUT/'balances.csv', checks)
    c.save(OUT/'flux.csv', flux)


def free():
    first = None
    for rule in ['nearest', 'local', 'supported']:
        path = OUT/f'free-{rule}'
        r = c.table(path, 'history')
        assert len(r) == 251 and int(float(r[-1]['t'])) == 0
        assert first is None or first == r[0]['digest']
        first = r[0]['digest']
        print(rule, 'peak', max(float(x['peak']) for x in r), 'detached',
              max(float(x['detached']) for x in r), 'sea', r[-1]['sea'],
              'water error', max(abs(float(x['water'])-1335e6) for x in r))
        assert all(float(x['matched_m2']) <= float(x['removed_m2'])+.001 for x in r[1:])


if __name__ == '__main__':
    if sys.argv[1] == 'free':
        free()
    else:
        prescribed(sys.argv[1:])
