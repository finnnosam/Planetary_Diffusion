"""Native grid hypsometry, exact repeats and thresholds. No changes to water in the solver."""
from audit import BASE, OUT, np, rio, table, csv, degrees


def peak(z,a,lo=-100,hi=300):
    part = z[(z>lo)&(z<hi)]
    rounded = np.rint(part).astype(int)
    centre = np.bincount(rounded-lo).argmax()+lo
    values,counts = np.unique(part[rounded==centre],return_counts=True)
    return values[counts.argmax()],counts.max()*a,counts.sum()*a


def main():
    rows, masks = [], {}
    with (OUT/'inventory.csv').open() as f:
        for row in csv.DictReader(f):
            if row['version']!='v0' or int(row['age'])>250:
                continue
            t = int(row['age'])
            with rio.open(next((BASE/'Maps').rglob(f'raster_final_filled_{t}.tif'))) as ds:
                z = ds.read(1)
                a = ds.res[0]*ds.res[1]/1e12
                # Independent of whether the largest near-sea band is dry or wet.
                level,exact,band = peak(z,a)
                masks[str(t)] = degrees(ds,(z==level).astype(float))
            # Airy partial loading of newly submerged material in the paper.
            implied = float(row['dSL']) + float(level)*(2273/3300 if level<0 else 1)
            rows.append(dict(age=t,level_m=level,exact_mkm2=exact,band_mkm2=band,
                             implied_original_m=implied,
                             below25_mkm2=a*((z<=0)&(z>-25)).sum(),
                             above25_mkm2=a*((z>0)&(z<=25)).sum(),
                             exposed_mkm2=a*(z>0).sum(),
                             seam_flip_pct=100*((z[:,0]>0)!=(z[:,-1]>0)).mean()))
    table('levels',rows)
    np.savez_compressed(OUT/'fractions.npz',**masks)


if __name__=='__main__':
    main()
