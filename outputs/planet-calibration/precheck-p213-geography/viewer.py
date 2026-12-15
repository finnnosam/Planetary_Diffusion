"""Keep the interactive comparison fixed. Show the Africa test separately in a static diagnostic."""
import base64
from pathlib import Path
import json

from matplotlib.font_manager import findfont
from PIL import Image, ImageDraw, ImageFont, ImageColor
from scripts.earth_history import projection, COLORS, LINK, encode, code
from planet_reviews.atlas_terrain import readings
from measure import OUT, RUN, AGES, np, csv


def main():
    with (OUT/'comparison.csv').open() as f:
        stats = {r['mode']+r['age']: {k:float(v) for k,v in r.items() if k!='mode'} for r in csv.DictReader(f)}
    with (RUN/'metrics.json').open() as f:
        previous = json.load(f)
    packed = []
    colors = ['#e0edf2','#ce612e','#7655a6','#12695f']
    palette = np.array([ImageColor.getrgb(c) for c in COLORS], np.uint8)
    dates = [250,200,150,100,0]
    poster = Image.new('RGB',(1500,1420),'#f8f7f1')
    draw = ImageDraw.Draw(poster)
    ink = '#193449'
    font = ImageFont.truetype(findfont('DejaVu Sans'),18)
    for i, title in enumerate(('Original PALEOMAP', 'PALEOMAP aligned using Africa', 'Prescribed Earth · original scaling')):
        draw.text((90+i*485,15),title,ink,font=font)
    mask,i,j = projection(228)
    for t in AGES:
        with np.load(OUT/f'{t:03}.npz') as f:
            fields = dict(f)
        entry = dict(age=t)
        for k,a in fields.items():
            if k == "aligned":
                continue
            if a.dtype == bool:
                entry[k] = base64.b64encode(np.packbits(a)).decode('ascii')
            else:
                entry[k] = encode(a)
                ref = previous['terrain']['earth' if k=='raw' else k][str(t)]['raw']
                assert readings(a)['raw'] == ref
        if t==0:
            np.testing.assert_array_equal(fields['raw'], fields['aligned'])
        packed.append(entry)
        if t in dates:
            top = 54+dates.index(t)*265
            draw.text((10, top+103), f'{t} Ma', ink, font=font)
            for col, field in enumerate(('raw','aligned','measured')):
                pixels = np.zeros((*mask.shape, 3),np.uint8)
                pixels[mask] = palette[code(fields[field])[i,j]]
                poster.paste(Image.fromarray(pixels), (85+col*479,top),Image.fromarray(mask))
    draw.text((24,1370),'PALEOMAP · Scotese & Wright (2018), CC BY 4.0   /   Centre map rotated using Africa at each date   /   Simulation unchanged',ink,font=font)
    poster.save(OUT/'comparison.png')
    data = dict(frames=packed, colors=COLORS, overlap=colors, stats=stats)
    page = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    page = page.replace('@@LINK@@',LINK).replace('@@DATA@@',json.dumps(data,allow_nan=False))
    (OUT/'index.html').write_text(page,encoding='utf8')
    print(len(packed), 'dates', len(page), 'characters')


if __name__ == '__main__':
    main()
