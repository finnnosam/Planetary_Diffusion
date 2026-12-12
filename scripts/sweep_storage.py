"""Read-only inventory of expendable historical sweep snapshots.

Count each file once even when controls share hard links. Only list a file
when every link belongs to the selection. Do not follow junctions or symlinks.
"""
import argparse
from collections import defaultdict
import csv
from datetime import datetime
import os
from pathlib import Path
import re
import stat

from planet_grid.paths import OUTPUTS

SNAPSHOT = re.compile(r'planet-calibration/(sweep-(2026(?:10|11)\d{2})-\d{6})/[^/]+/seed\d+/snapshots/t-(\d{4})\.0\.npz')


def candidate(relative, cutoff='20261130', recent='all'):
    match = SNAPSHOT.fullmatch(relative)
    if not match or match[2] > cutoff:
        return False
    age = int(match[3])
    if age <= 40 and (recent == 'all' or (recent == 'five' and age % 5 == 0)):
        return False
    return 0 < age < 250 and age % 50 != 0


def entries(root):
    with os.scandir(root) as directory:
        for item in directory:
            info = item.stat(follow_symlinks=False)
            if stat.S_ISLNK(info.st_mode) or getattr(info, 'st_file_attributes', 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
                continue
            if stat.S_ISDIR(info.st_mode):
                yield from entries(item.path)
            elif stat.S_ISREG(info.st_mode):
                # On Windows DirEntry.stat does not always provide the link count.
                yield Path(item.path), os.stat(item.path, follow_symlinks=False)


def inventory(root):
    files = defaultdict(list)
    logical = 0
    for path, info in entries(root):
        logical += info.st_size
        if not info.st_ino:
            raise ValueError(f'No file ID for {path}')
        files[info.st_dev, info.st_ino].append((path.relative_to(root).as_posix(), info))
    return logical, files


def select(files, cutoff, recent):
    for links in files.values():
        if len(links) == links[0][1].st_nlink and all(candidate(name, cutoff, recent) for name, _ in links):
            yield links


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--through', choices=['20261031', '20261130'], default='20261130')
    parser.add_argument('--recent', choices=['all', 'five', 'none'], default='all',
                        help='Keep every save, each 5 Myr, or only the present within the final 40 Myr')
    args = parser.parse_args()
    logical, files = inventory(OUTPUTS)
    selected = list(select(files, args.through, args.recent))
    out = OUTPUTS/'storage'/datetime.now().strftime('%Y%m%d-%H%M%S-%f.csv')
    out.parent.mkdir(exist_ok=True)
    with out.open('x', encoding='utf-8', newline='') as f:
        rows = csv.writer(f)
        rows.writerow(['path_relative_to_outputs', 'file_id', 'links', 'bytes', 'modified_ns'])
        for links in selected:
            for name, info in links:
                rows.writerow([name, str(info.st_ino), info.st_nlink, info.st_size, info.st_mtime_ns])
    print('Logical GB', round(logical/1e9, 3))
    print('Unique GB', round(sum(group[0][1].st_size for group in files.values())/1e9, 3))
    print('Selected GB', round(sum(group[0][1].st_size for group in selected)/1e9, 3))
    print('Paths', sum(map(len, selected)), 'unique files', len(selected))
    print('Inventory only. No files deleted.', out)


if __name__ == '__main__':
    main()
