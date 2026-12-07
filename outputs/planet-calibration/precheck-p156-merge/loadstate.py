"""Pass 156: load a simulation pickled by save_state.py (ducc0's module put back)."""
import sys, glob, pickle
sys.path[:0] = glob.glob('packages/*/src')


def load_state(path):
    import ducc0
    with open(path, 'rb') as f:
        sim = pickle.load(f)
    for o in vars(sim).values():
        if hasattr(o, 'sht'):
            o.sht = ducc0.sht.experimental
    return sim
