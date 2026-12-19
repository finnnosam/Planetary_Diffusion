"""Shared paths and prescribed inputs for pass 271."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p270-inventory'))
from inventory270 import OUT as LAST, np, save, read, file, supply, areas, mf, R, CODES, UNIT, WALL
OUT = LAST.parent/'earth-transport-271'
OUT.mkdir(exist_ok=True)
