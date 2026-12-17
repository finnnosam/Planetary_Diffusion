"""Withhold the suspect handoff in isolation, retaining the original polarity."""
from unittest.mock import patch
import trace234 as replay
from trace234 import OUT, forced


def run():
    original = forced.change_host

    def keep(g,src,dst,donors,*args,**kwargs):
        if src.id==7 and dst.id==13:
            donors = donors[src.cont[donors]]
        return original(g,src,dst,donors,*args,**kwargs)

    with patch.object(forced,'change_host',keep),patch.object(replay,'OUT',OUT/'retain'):
        replay.run(100,70,trial=True,checkpoint=OUT)


if __name__=='__main__':
    run()
