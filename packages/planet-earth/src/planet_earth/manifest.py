"""The Earth datasets the planet is compared with: what each is, where to get it, which files the code reads, and
their SHA-256 checksums. The data are not part of the repository; put them under data/ (or set PLANET_DATA).

  python -m planet_earth.manifest            list the datasets and check that the files are there (and their checksums)
  python -m planet_earth.manifest --record   compute the checksums of the files present and save them with the package
"""
import argparse
import hashlib
import json
from pathlib import Path

from planet_grid.paths import DATA

CHECKSUMS = Path(__file__).with_name('data_checksums.json')

DATASETS = [
    {'key': 'paleoatlas', 'name': 'Scotese PaleoAtlas v3, PALEOMAP Global Plate Model (CC BY 4.0)',
     'files': ['ScoteseAtlas208/PALEOMAP_PlateModel.rot', 'ScoteseAtlas208/PALEOMAP_PlatePolygons.gpml'],
     'source': 'https://www.earthbyte.org/webdav/ftp/earthbyte/Scotese_PaleoAtlas_v3.zip',
     'note': 'Extract the two files from the PALEOMAP Global Plate Model folder. '
             'Only the smooth registration uses the polygons.',
     'used_by': 'Optional Earth Start and Earth Motion relief registration at 250 Ma (pass 208)'},
    {'key': 'blue_habitats', 'name': 'Harris et al. (2014), Geomorphology of the oceans, CC BY 4.0',
     'files': [f'BlueHabitats/{layer}.{ext}' for layer in ('Plateaus', 'Ridges')
               for ext in ('shp', 'shx', 'prj', 'dbf')],
     'source': 'https://www.bluehabitats.org/?page_id=58', 'doi': '10.1016/j.margeo.2014.01.011',
     'note': 'Two WGS84 shapefiles from the global seafloor geomorphic features map, excluding spreading ridges.',
     'used_by': 'Incoming plate geography on the Nazca and Cocos margins (pass 189)'},
    {'key': 'slab2', 'name': 'Slab2 (Hayes 2018, USGS), South America and Central America',
     'files': [f'Slab2/{region}_slab2_{field}_{date}.grd'
               for region, date in [('sam', '02.23.18'), ('cam', '02.24.18')]
               for field in ('dep', 'dip', 'unc')],
     'source': 'https://doi.org/10.5066/F7PV6JNV', 'doi': '10.5066/F7PV6JNV',
     'note': 'ScienceBase items 5aa41473e4b0b1c392eaaf2d and 5aa31127e4b0b1c392ea3e68. '
             'Original 2018 slab surface, negative depth in km, dip in degrees and depth uncertainty in km.',
     'used_by': 'Modern slab profile and transfer tests (pass 188 onward)'},
    {'key': 'navdat', 'name': 'North American Volcanic and Intrusive Rock Database (NAVDAT, 27 Nov 2007 snapshot)',
     'files': ['NAVDAT/MajorElementsAsReported_11-27-2007.zip'],
     'source': 'https://www.navdat.org/datafiles',
     'note': 'MajorElementsAsReported. Use reported numeric AGE rather than the calculated midpoint.',
     'used_by': 'Western US check of reconstructed arc exposure and timing (pass 186)'},
    {'key': 'ihfc', 'name': 'Global Heat Flow Database, release 2024, version 2026.03 (IHFC, CC BY 4.0)',
     'files': ['IHFC/GHFBD-R2024_v.2026-03.zip'],
     'source': 'https://datapub.gfz-potsdam.de/download/10.5880.FIDGEO.2024.014-VEueRf/GHFBD-R2024_v.2026-03.zip',
     'doi': '10.5880/fidgeo.2024.014',
     'used_by': 'Modern continental heat flow versus thermal lithosphere geography (pass 185)'},
    {'key': 'etopo', 'name': 'ETOPO 2022 global relief model, 30 arc-second surface elevation (NOAA NCEI)',
     'files': ['etopo_2022_30s_surface.tif'],
     'source': 'https://www.ncei.noaa.gov/products/etopo-global-relief-model', 'doi': '10.25921/fd45-gt74',
     'note': 'the recorded checksum is that of NCEI\'s ETOPO_2022_v1_30s_N90W180_bed.tif (1,624,895,430 bytes), the '
             'BED elevation, not the surface file (1,585,813,987 bytes): every Earth reference so far was built from '
             'the bed. The two differ only under ice, and the reviews leave the ice sheets out by region '
             '(reference.ice_mask); found 5 Dec 2026, journal 198 section 5',
     'used_by': 'Earth on the cube grids (planet_earth.reference): hypsometry, texture, elevation tests'},
    {'key': 'etopo_10m', 'name': 'ETOPO 2022 at 10 arc-minutes (2160 x 1080, WGS 84 + EGM2008 heights)',
     'files': ['etopo_10m.tif'],
     'source': 'a 10 arc-minute version of the ETOPO 2022 surface grid above, as used by Terrain Diffusion '
               '(https://github.com/xandergos/terrain-diffusion); the checksum pins the copy in use',
     'doi': '10.25921/fd45-gt74',
     'used_by': 'the meso training set (planet_meso.build_dataset --dem data/etopo_10m.tif)'},
    {'key': 'crust1', 'name': 'CRUST1.0 global crustal model, 1 degree (Laske et al. 2013)',
     'files': ['crust1/crsthk.xyz', 'crust1/sedthk.xyz', 'crust1/CNtype1-1.txt', 'crust1/CNtype1_key.txt'],
     'source': 'https://igppweb.ucsd.edu/~gabi/crust1.html',
     'used_by': 'continental crust thickness, margins, crust types (planet_reviews.crust_review, margin_width, interior_probe)'},
    {'key': 'crust1_layers', 'name': 'CRUST1.0 full model: eight layers per 1 degree cell (boundaries, vp, vs, rho; '
                                     'Laske et al. 2013)',
     'files': ['crust1/crust1.0/crust1.bnds', 'crust1/crust1.0/crust1.rho', 'crust1/crust1.0/crust1.vp',
               'crust1/crust1.0/crust1.vs', 'crust1/crust1.0/readme'],
     'source': 'https://igppweb.ucsd.edu/~gabi/crust1.html (crust1.0.tar.gz, unpacked; the checksums pin this copy)',
     'note': 'bnds: tops of water, ice, three sediments, three crystalline layers, and the Moho (km, negative down); its '
             'crust (bottom of water to Moho) and sediment match crsthk.xyz / sedthk.xyz exactly (29 Nov)',
     'used_by': 'the column density against crust thickness on ordinary crust (journal 176)'},
    {'key': 'crust1_summary','name': 'CRUST1.0 continental summary (derived on 23 Oct 2026, not a download)',
     'files': ['crust1/crust1-continental-summary.json'], 'derived': True,
     'source': 'computed from CRUST1.0 crsthk.xyz and CNtype1-1.txt (continental types, cos-latitude weights)',
     'used_by': 'planet_reviews.crust_review (Earth line), tests/test_crust_reviews.py'},
    {'key': 'bird2003', 'name': 'PB2002 plate boundaries, orogens and boundary steps (Bird 2003, G-cubed)',
     'files': ['tectonicplates-master/GeoJSON/PB2002_boundaries.json', 'tectonicplates-master/GeoJSON/PB2002_orogens.json',
               'tectonicplates-master/PB2002_steps.dbf'],
     'source': 'https://github.com/fraxen/tectonicplates', 'doi': '10.1029/2001GC000252',
     'used_by': 'orogens and boundaries (planet_earth.bird), boundary lengths and rates (planet_reviews.trench_origin)'},
    {'key': 'globsed', 'name': 'GlobSed v3 total sediment thickness of the oceans (Straume et al. 2019)',
     'files': ['GlobSed/V3/GlobSed_package3/ArcGIS_ascii/globsed-v3.asc'],
     'source': 'https://b2find.eudat.eu/dataset/3c5b69bd-5632-530b-92ab-2dbded62588f', 'doi': '10.1029/2018GC008115',
     'used_by': 'ocean-floor sediment (planet_earth.sediment, planet_reviews.ocean_sediment_probe)'},
    {'key': 'gsrm', 'name': 'Global Strain Rate Model v2.1, average strain (Kreemer et al. 2014)',
     'files': ['gsrm/GSRM_average_strain_v2.1.txt'],
     'source': 'https://geodesy.unr.edu/cornekreemer/gsrm.htm', 'doi': '10.1002/2014GC005407',
     'used_by': "Earth's deforming crust (planet_earth.deformation)"},
    {'key': 'octopus', 'name': 'OCTOPUS v2 basin-averaged 10Be erosion rates, CRN global collection (Codilean et al. 2022)',
     'files': ['octopus/crn_int_basins.json'],
     'source': 'https://essd.copernicus.org/articles/14/3695/2022/', 'doi': '10.5194/essd-14-3695-2022',
     'note': 'WFS layer be10-denude:crn_int_basins as GeoJSON, EPSG:4326',
     'used_by': 'the erosion-law check (scripts/erosion_law_check.py)'},
    {'key': 'seton2020', 'name': 'Present-day ocean-floor age grid (Seton et al. 2020)',
     'files': ['EarthByte/Grids/age.2020.1.GTS2012.2m.grd'],
     'source': 'https://www.earthbyte.org/webdav/ftp/earthbyte/agegrid/2020/Grids/', 'doi': '10.1029/2020GC009214',
     'used_by': 'ocean-floor age and production (planet_earth.seafloor_age, planet_reviews.plate_pieces_review)'},
    {'key': 'mantle', 'name': 'Mantle tomography (SMEAN2, Becker 2016; S40RTS, Ritsema et al. 2011), the radial viscosity '
                              "profile 'sh08' (attributed to Steinberger & Holme 2008) and EGM2008's non-hydrostatic geoid "
                              '(two hydrostatic corrections: Chambat et al. 2010, Nakiboglu 1982), from SEATREE',
     'files': ['mantle/smean2.31.m.ab', 'mantle/s40rts.31.m.ab', 'mantle/visc.sh08',
               'mantle/egm2008-hc-geoid.chambat.31.ab', 'mantle/egm2008-hc-geoid.nakiboglu.ab'],
     'source': 'https://github.com/thwbecker/seatree (python3/data/hc/, commit 940df70); data/mantle/SOURCE.txt',
     'used_by': "Slab flow (planet_tectonics.mantle_flow: the viscosity) and D's Earth reference "
                '(planet_reviews.mantle_flow_earth, planet_reviews.dynamic_topography; the geoid: pass 50)'},
    {'key': 'historical_geoid', 'name': 'Historical model geoids, polar wander and flooding constraints',
     'files': [], 'optional': True, 'folder': 'historical_geoid',
     'source': 'docs/planet-layer/journal/321_2026-12-18_geoid-data.md',
     'note': 'python -m scripts.fetch_geoid_history checks the source hashes and original ZIP member CRCs.',
     'used_by': 'scripts.geoid_history for historical mantle diagnostics. Only the modern geoid is observed.'},
    {'key': 'vd2020', 'name': "Residual topography to degree 30: the spherical-harmonic coefficients of Valentine & "
                              "Davies (2020)'s posterior model of the high-accuracy oceanic spot data (mean and standard "
                              'error per coefficient, km, orthonormal real harmonics, water-loaded)',
     'files': ['mantle/vd2020_sph_coeff_high_accuracy_spot.dat'],
     'source': 'https://github.com/valentineap/DynamicTopographyGP (paper_supplementary_data/'
               'sph_coeff_high_accuracy_spot.dat, commit 6ebf7a4); data/mantle/SOURCE.txt', 'doi': '10.1029/2020GC009240',
     'used_by': "flow_power 'measured' (planet_tectonics.mantle.VD2020_POWER_KM2, tabulated from this file; "
                'tests/test_dyn_measured.py recomputes the table)'},
    {'key': 'riveratlas', 'name': 'HydroATLAS RiverATLAS v1.0 (Linke et al. 2019); optional, not used yet',
     'files': [], 'optional': True, 'folder': 'RiverATLAS_Data_v10_shp',
     'source': 'https://www.hydrosheds.org/hydroatlas', 'doi': '10.6084/m9.figshare.9890531',
     'used_by': 'drainage validation of the landscape stage (planned)'},
    # Independent Moho estimates (downloaded by the user, 28 Nov 2026; journal 171), for Astra's tests 1 and 3 of
    # journal 169; put on the n = 217 grid by outputs/planet-calibration/precheck-p122-moho/moho_on_grid.py
    {'key': 'moho_usgs', 'name': 'Depth to Moho GeoTIFF grids for the US, Canada (Shen & Ritzwoller 2016; Zhang et al. '
                                 '2019; Schetselaar & Snyder 2017) and Australia (AusMoho), USGS CMMI data release',
     'files': ['moho/usgs_na_au/GeophysicsMoho_USCanada.zip', 'moho/usgs_na_au/GeophysicsMoho_Australia.zip',
               'moho/usgs_na_au/GeophysicsMoho_USCanada_Australia.xml'],
     'source': 'https://www.sciencebase.gov/catalog/item/61cdf5f9d34ed79293fc8712', 'doi': '10.5066/P970GDD5',
     'used_by': 'independent crust thickness against CRUST1.0 (pass 122 onward)'},
    {'key': 'moho_grad2009', 'name': 'Moho depth map of the European Plate (Grad, Tiira & ESC Working Group 2009), '
                                     '0.1 deg netCDF with uncertainty',
     'files': ['moho/europe_grad2009/Europe_moho_depth_2007.grd.gz', 'moho/europe_grad2009/Europe_moho_uncertainty_2007.grd.gz'],
     'source': 'https://www.seismo.helsinki.fi/mohomap/', 'doi': '10.1111/j.1365-246X.2008.03919.x',
     'used_by': 'independent crust thickness against CRUST1.0 (pass 122 onward; reliable inside 28-86 N, 40 W-70 E)'},
    {'key': 'moho_ausmoho_points', 'name': 'AusMoho measured Moho points (Kennett et al. 2011; Moho-points19)',
     'files': ['moho/ausmoho/Moho-points19.zip'],
     'source': 'https://auspass.edu.au/research/AuSREM/AusMoho', 'doi': '10.25911/5cf751c17b3d4',
     'used_by': 'independent crust thickness at measured points (pass 122 onward)'},
    {'key': 'moho_alps_rf', 'name': 'Moho depths beneath the European Alps from receiver functions (ESSD 2023)',
     'files': ['moho/alps_rf/moho_depths_all.csv'],
     'source': 'https://zenodo.org/record/7695125',
     'used_by': 'thick-crust check (pass 122 onward)'},
    {'key': 'moho_szwillus2019', 'name': 'Global Moho depth from kriged active-source seismic data (Szwillus et al. '
                                         '2019), Data Set S3, 1 deg, with uncertainty',
     'files': ['moho/szwillus2019/jgrb53251-sup-0003-data_set_si-s03.txt'],
     'source': 'https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2018JB016593 (Supporting Information, Data Set '
               'S3; sha256 also recorded by github.com/compgeolab/szwillus-moho-depth)', 'doi': '10.1029/2018JB016593',
     'used_by': 'global cross-check of crust thickness (shares source data with CRUST1.0)'},
    {'key': 'moho_sam2019', 'name': 'South America crustal thickness compilation and Moho map (Rivadeneyra-Vera et al. '
                                    '2019, JGR; with Assumpcao et al. 2013 points)',
     'files': ['moho/sam_rivadeneyra2019/Compilation_SAm2013.IXYEHU_ref_v2019Mar25.dat',
               'moho/sam_rivadeneyra2019/Compilation_SAm2013-2018.IXYEHUku_ref_v2019Mar25.dat',
               'moho/sam_rivadeneyra2019/Compilation_SAm2018_2019.IXYEHUku_ref_v2019Mar25.dat',
               'moho/sam_rivadeneyra2019/RivadeneyraVera_etal_JGR2019Mar24.IXYEHU.dat',
               'moho/sam_rivadeneyra2019/Moho_SAm_Rivadeneyra_etal_JGR_v2019Mar25.grd'],
     'source': 'https://zenodo.org/records/2604359 (md5s as listed there)',
     'used_by': 'thick-root (Andes) and ordinary crust thickness against CRUST1.0 (journal 173)'},
    {'key': 'moho_china_he2014', 'name': 'Moho depth and Vp/Vs of continental China from receiver functions (He et al. '
                                         '2014, GJI 199:1910; Table S2 stations, Table S3 0.5 deg map)',
     'files': ['moho/Tibet_He2014/ggu365_Supplementary_Data.zip'],
     'source': 'https://academic.oup.com/gji/article/199/3/1910/620419 (Supplementary Data)',
     'doi': '10.1093/gji/ggu365',
     'used_by': 'thick-root (Tibet) crust thickness against CRUST1.0 (journal 173)'},
]


def sha256(path, block=1 << 24):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(block), b''):
            h.update(chunk)
    return h.hexdigest()


def check(data=DATA, verify=True):
    """{dataset key: [(file, status)]}; status is 'ok', 'missing', 'changed' (checksum differs) or 'present' (no
    checksum recorded)."""
    sums = json.loads(CHECKSUMS.read_text()) if CHECKSUMS.exists() else {}
    out = {}
    for d in DATASETS:
        rows = []
        for f in d['files']:
            p = Path(data)/f
            if not p.exists():
                rows.append((f, 'missing'))
            elif verify and f in sums:
                rows.append((f, 'ok' if sha256(p) == sums[f] else 'changed'))
            else:
                rows.append((f, 'present'))
        if d.get('folder'):
            rows.append((d['folder']+'/', 'present' if (Path(data)/d['folder']).is_dir() else 'missing (optional)'))
        out[d['key']] = rows
    return out


def record(data=DATA):
    sums = {f: sha256(Path(data)/f) for d in DATASETS for f in d['files'] if (Path(data)/f).exists()}
    CHECKSUMS.write_text(json.dumps(sums, indent=1, sort_keys=True)+'\n')
    return sums


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--record', action='store_true', help='save the checksums of the files present')
    p.add_argument('--no-verify', action='store_true', help='check presence only (skip the checksums)')
    a = p.parse_args()
    if a.record:
        sums = record()
        print(f'{len(sums)} checksums written to {CHECKSUMS}')
    print(f'data folder: {DATA}')
    res = check(verify=not a.no_verify)
    bad = 0
    for d in DATASETS:
        print(f"\n{d['name']}\n  source: {d['source']}" + (f"  (doi:{d['doi']})" if d.get('doi') else '')
              + (f"\n  note: {d['note']}" if d.get('note') else '') + f"\n  used by: {d['used_by']}")
        for f, st in res[d['key']]:
            print(f'  {st:8s} {f}')
            bad += st in ('missing', 'changed')
    print(f"\n{'all required files present' if not bad else f'{bad} required file(s) missing or changed'}")
    raise SystemExit(1 if bad else 0)


if __name__ == '__main__':
    main()
