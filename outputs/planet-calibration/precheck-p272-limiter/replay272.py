"""Recover the actual fronts of the 81 Ma cohort including delayed payments."""
from base272 import OUT, patch, read
import replay271

if __name__=='__main__':
    with patch.object(replay271,'OUT',OUT):
        replay271.main(100,74)
    assert all(row['digest']=='True' for row in read(OUT/'replay.csv'))
