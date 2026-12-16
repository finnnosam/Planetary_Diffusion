import numpy as np
from events224 import descents


def test_ongoing_lowering_at_youngest_endpoint():
    assert list(descents([10, 20, 45, 40, 70, 0])) == [(4,0)]


def test_separate_episodes_ignore_small_reversals():
    assert list(descents([85, 30, 90, 60, 55, 59, 100])) == [(2,1),(6,4)]


def test_no_large_fall_in_recovery():
    assert not list(descents(np.arange(100, 0, -1)))
    assert not list(descents([0, 23, 4, 22]))
