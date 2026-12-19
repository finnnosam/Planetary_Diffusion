"""Fetch dated mantle-model grids and two geological constraints. Run from repo root.

The 23 GB ZIP stays on Zenodo. Read only the MF0 geoid entries through 250 Ma.
Use the ZIP64 directory to compute exact byte ranges. Never execute archive code.
"""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import struct
import subprocess
import zipfile
import zlib
from planet_grid.paths import DATA

ROOT = DATA/'historical_geoid'
PMC = 'https://pmc-oa-opendata.s3.amazonaws.com/PMC12756311.1/'
MF = 'https://zenodo.org/records/10868304/files/MF.zip?download=1'
SIZE = 23205182892
VAES = 'https://codeload.github.com/bramvaes/TPW/zip/ee44d00dfd12a1883dff3bbce3dc7aa52cb714aa'
DOMEIER = 'https://zenodo.org/records/21482018/files/TPW_inversion_v.2.zip?download=1'
SOURCES = [
    ('MF-directory.bin', MF, 524288, '8e4e56f83a78e44fa72242ddea526dc668360139cd07320498403919433733de'),
    ('vaes.zip', VAES, 1636875, '38f9f5a281ea72ea8eebc473c2efe41e975f1d8340d6d47818beb179297cde4f'),
    ('domeier.zip', DOMEIER, 32970736, 'f59a42776bbd71064919e5f865ab2668719c4755c5bc054e97bd198aade370b9'),
    ('antarctic.xml', PMC+'PMC12756311.1.xml', 147560,
     '6411edb8bc07b3493db00a82ed97884adf7a5d13487f653d1987ffe18b3469b6'),
]
for suffix, length, digest in [
    ('Fig2_HTML.jpg', 215859, 'f2790925fd1c8f3c636d22d66ced12991561e0ac37ad2b339eeda00a7377f32d'),
    ('Fig3_HTML.jpg', 77844, 'c0398705681e0abfa372ae3d578ab52dac8bfc4e5bd9a5e6d45a941b06422a7b'),
    ('Fig4_HTML.jpg', 81935, '87393971478e5ccb68384e66f84f5a0b50ece9e518dff9623636905226e8dd3b'),
    ('MOESM1_ESM.docx', 17163878, '59b47bfaef65dfa761882c1e161dd670d51f1354191e35e37a53ffb88e8051e7'),
]:
    filename = '41598_2025_28606_'+suffix
    SOURCES.append((filename, PMC+filename, length, digest))
KINDS = ('geoid', 'geoid_nolvv')
AGES = range(0, 251, 5)


def download(url, size, start=None):
    args = ['curl', '--fail', '--silent', '--show-error', '--location', '--max-time', '240',
            '--max-filesize', str(size), '--proto', '=https']
    if start is not None:
        args.extend(['--range', f'{start}-{start+size-1}'])
    data = subprocess.run(args+[url], check=True, stdout=subprocess.PIPE).stdout
    if len(data) != size:
        raise ValueError(f'Expected {size} bytes, received {len(data)}')
    return data


def directory():
    for name, url, size, sha in SOURCES:
        path = ROOT/name
        data = path.read_bytes() if path.exists() else download(url, size, SIZE-size if url == MF else None)
        if hashlib.sha256(data).hexdigest() != sha:
            raise ValueError(f'Unexpected contents of {name}')
        if not path.exists():
            path.write_bytes(data)
    # Relocate only the central directory pointers in a working copy of the
    # verified trailer. Leave the individual archive member offsets absolute.
    buf = bytearray((ROOT/'MF-directory.bin').read_bytes())
    for i in (len(buf)-34, len(buf)-50):
        absolute, = struct.unpack_from('<Q', buf, i)
        struct.pack_into('<Q', buf, i, absolute-SIZE+len(buf))
    with zipfile.ZipFile(io.BytesIO(buf)) as archive:
        return archive.infolist()


def ranges(infos):
    for kind in KINDS:
        folder = ROOT/'MF0'/kind
        folder.mkdir(parents=True, exist_ok=True)
        for age in AGES:
            name = f'{kind}_{age:04d}.h5'
            entry = f'MF/MF0/{kind}/{name}'
            i = next(i for i,v in enumerate(infos) if v.filename == entry)
            yield folder/name, infos[i], infos[i+1].header_offset


def fetch(item):
    path, info, end = item
    if path.exists():
        data = path.read_bytes()
    else:
        pos = info.header_offset
        chunk = download(MF, end-pos, pos)
        n, extra = struct.unpack_from('<HH', chunk, 26)
        if (chunk[:4] != b'PK\x03\x04' or chunk[30:30+n].decode() != info.filename
                or info.compress_type != zipfile.ZIP_DEFLATED or info.file_size != 8308344):
            raise ValueError(f'Unexpected entry for {path}')
        offset = 30+n+extra
        dec = zlib.decompressobj(-15)
        data = dec.decompress(chunk[offset:offset+info.compress_size], info.file_size+1)
        if not dec.eof:
            raise ValueError(f'Incomplete entry for {path}')
    if len(data) != info.file_size or zlib.crc32(data) != info.CRC:
        raise ValueError(f'Failed ZIP integrity check for {path}')
    if not path.exists():
        path.write_bytes(data)
        print(path, flush=True)


def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    items = list(ranges(directory()))
    total = sum(end-info.header_offset for _,info,end in items)+sum(row[2] for row in SOURCES)
    if total >= 500_000_000:
        raise ValueError('Download budget exceeded')
    print(f'{total:,} source bytes for a fresh installation', flush=True)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(fetch, items))
    print(f'{len(items)} grids verified')


if __name__ == '__main__':
    main()
