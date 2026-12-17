"""Replay the younger end of the 42–25 Ma test with grid 42 included."""
import sys
from unittest.mock import patch
import trace239 as trace
from trace239 import OUT


if __name__=='__main__':
    with patch.multiple(trace,IDS=(5,59,42),OUT=OUT/'override'):
        trace.run(sys.argv[1],25)
