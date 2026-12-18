"""Replay matched 124–100 Ma cohorts using exactly the same flow as the reference run."""
import sys
from unittest.mock import patch
from run246 import run, tag, OUT
import labels245

if __name__=='__main__':
    name = sys.argv[1]
    mode = sys.argv[2] if len(sys.argv)>2 else 'lateral'
    with patch.object(labels245,'OUT',OUT/tag(name,mode=mode)):
        run(name,mode=mode,labels=labels245.Labels())
