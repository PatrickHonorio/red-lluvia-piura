"""Descarga datos para las figuras del artículo (corre en GitHub Actions)."""
import os, re, json, math, datetime as dt, requests, numpy as np
from netCDF4 import Dataset
O = 'salida'; os.makedirs(O, exist_ok=True)
S = requests.Session(); S.headers['User-Agent'] = 'red-lluvia-piura/1.0'
# 1) Imagen satelital de fondo (Esri World Imagery)
ESRI = 'https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/export'
for name, bb, size in [('region', (-81.25, -5.85, -79.55, -4.40), (3000, 2560)),
                       ('ciudad', (-80.76, -5.30, -80.55, -5.12), (2600, 2230)),
                       ('peru', (-82.0, -18.6, -68.4, 0.2), (1800, 2480))]:
    try:
        r = S.get(ESRI, params=dict(bbox=','.join(map(str, bb)), bboxSR=4326, imageSR=4326, size=f'{size[0]},{size[1]}', format='jpg', f='image'), timeout=120)
        r.raise_for_status(); open(f'{O}/esri_{name}.jpg', 'wb').write(r.content)
        json.dump(dict(bbox=bb, size=size, fuente='Esri World Imagery (Esri, Maxar, Earthstar Geographics)'), open(f'{O}/esri_{name}.json', 'w'))
        print('esri', name, len(r.content))
    except Exception as e: print('ERROR esri', name, e)
# 2) GOES-19 ABI banda 13 (10.3 µm): recortes sobre Piura
B = 'https://noaa-goes19.s3.amazonaws.com'
TIMES = ['2026-11-26T18:00', '2026-11-26T21:00', '2026-11-27T00:00', '2026-11-27T03:00', '2026-11-27T06:00', '2026-11-27T09:00',
         '2026-12-04T21:00', '2026-12-04T23:00', '2026-12-05T01:00', '2026-12-05T03:00', '2026-11-20T21:00']
LAT0, LAT1, LON0, LON1 = -7.5, -2.5, -83.0, -77.5
def listar(prefix):
    r = S.get(B + '/', params={'list-type': '2', 'prefix': prefix}, timeout=60); r.raise_for_status()
    return re.findall(r'<Key>([^<]+)</Key>', r.text)
def latlon(X, Y, H, a, b, l0):
    A = np.sin(X)**2 + np.cos(X)**2 * (np.cos(Y)**2 + (a*a/(b*b)) * np.sin(Y)**2)
    Bq = -2 * H * np.cos(X) * np.cos(Y); C = H*H - a*a
    with np.errstate(invalid='ignore'):
        rs = (-Bq - np.sqrt(Bq*Bq - 4*A*C)) / (2*A)
        sx = rs*np.cos(X)*np.cos(Y); sy = -rs*np.sin(X); sz = rs*np.cos(X)*np.sin(Y)
        lat = np.degrees(np.arctan((a*a/(b*b)) * sz / np.sqrt((H - sx)**2 + sy**2)))
        lon = np.degrees(l0 - np.arctan(sy / (H - sx)))
    return lat, lon
for T in TIMES:
    try:
        t = dt.datetime.fromisoformat(T); doy = t.timetuple().tm_yday
        keys = [k for k in listar(f'ABI-L2-CMIPF/{t.year}/{doy:03d}/{t.hour:02d}/') if '-M6C13_' in k]
        if not keys: print('sin archivo', T); continue
        st = lambda k: dt.datetime.strptime(re.search(r'_s(\d{13})', k).group(1)[:11], '%Y%j%H%M')
        k = min(keys, key=lambda k: abs((st(k) - t).total_seconds()))
        fn = '/tmp/g.nc'; open(fn, 'wb').write(S.get(f'{B}/{k}', timeout=300).content)
        ds = Dataset(fn); p = ds['goes_imager_projection']
        H = p.perspective_point_height + p.semi_major_axis; a, b = p.semi_major_axis, p.semi_minor_axis; l0 = math.radians(p.longitude_of_projection_origin)
        x = ds['x'][:].filled(np.nan) if hasattr(ds['x'][:], 'filled') else ds['x'][:]
        y = ds['y'][:].filled(np.nan) if hasattr(ds['y'][:], 'filled') else ds['y'][:]
        Xs, Ys = np.meshgrid(x[::20], y[::20]); la, lo = latlon(Xs, Ys, H, a, b, l0)
        m = (la > LAT0 - 1) & (la < LAT1 + 1) & (lo > LON0 - 1) & (lo < LON1 + 1)
        ii, jj = np.where(m); i0, i1 = ii.min()*20, (ii.max()+1)*20; j0, j1 = jj.min()*20, (jj.max()+1)*20
        X, Y = np.meshgrid(x[j0:j1], y[i0:i1]); lat, lon = latlon(X, Y, H, a, b, l0)
        cmi = ds['CMI'][i0:i1, j0:j1]; cmi = cmi.filled(np.nan).astype('float32') if hasattr(cmi, 'filled') else cmi.astype('float32')
        tstart = re.search(r'_s(\d{14})', k).group(1)
        np.savez_compressed(f'{O}/goes19_C13_{T.replace(":", "").replace("-", "")}.npz', cmi=cmi, lat=lat.astype('float32'), lon=lon.astype('float32'), archivo=k, inicio=tstart)
        print('goes', T, k, cmi.shape); ds.close()
    except Exception as e: print('ERROR goes', T, e)
# 3) Ríos principales (OpenStreetMap, Overpass API)
try:
    q = '[out:json][timeout:120];(way["waterway"="river"](-5.95,-81.35,-4.35,-79.45););out geom;'
    r = S.post('https://overpass-api.de/api/interpreter', data={'data': q}, timeout=200); r.raise_for_status()
    feats = [dict(type='Feature', properties=dict(name=e.get('tags', {}).get('name', '')),
                  geometry=dict(type='LineString', coordinates=[[p['lon'], p['lat']] for p in e['geometry']]))
             for e in r.json()['elements'] if e.get('geometry')]
    json.dump(dict(type='FeatureCollection', features=feats), open(f'{O}/rios_osm.geojson', 'w'))
    print('rios', len(feats))
except Exception as e: print('ERROR rios', e)
