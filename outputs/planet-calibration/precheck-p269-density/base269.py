"""Shared inputs for the pass 269 comparisons."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p268-forcing'))
from history268 import OUT as LAST, CODES, Study, file, save, read, supply, np, Smooth, R, J
from area267 import inputs, mf, D, W
from audit265 import prod, rms

OUT = LAST.parent/'earth-density-269'
OUT.mkdir(exist_ok=True)
