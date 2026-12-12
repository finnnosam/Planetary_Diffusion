from types import SimpleNamespace

from scripts.sweep_storage import candidate, select


def test_snapshot_policy_and_hard_links():
    s = 'planet-calibration/sweep-20261114-120001/option/seed1001/snapshots/t-0090.0.npz'
    assert candidate(s)
    assert not candidate(s, cutoff='20261031')
    assert not candidate(s.replace('202611', '202612'))
    assert not candidate(s.replace('0090', '0100'))
    assert not candidate(s.replace('0090', '0040'))
    assert candidate(s.replace('0090', '0040'), recent='none')
    assert not candidate(s.replace('0090', '0040'), recent='five')
    assert candidate(s.replace('0090', '0039'), recent='five')
    assert not candidate(s.replace('-0090', '+0000'), recent='none')
    assert not candidate(s.replace('snapshots', 'reviews'))
    assert not candidate(s.replace('.npz', '-plates.json'))
    link = SimpleNamespace(st_nlink=2)
    group = [(s, link), (s.replace('option', 'control'), link)]
    assert list(select({1: group}, '20261130', 'all')) == [group]
    assert not list(select({1: group[:1]}, '20261130', 'all'))
    assert not list(select({1: [group[0], ('protected', link)]}, '20261130', 'all'))
