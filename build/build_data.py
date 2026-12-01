"""Export plate-model data for the public "where was it then?" page.

For each plate model this writes one file, site/data/<model>.json, holding:
  - the rotation file's poles (so the web page can rotate any point to any
    age itself, using the same maths as GPlates);
  - the model's static polygons (which plate a present-day location sits on,
    and from what age the model says that crust exists);
  - continent outlines and coastlines to draw on the map.

Only published plate models go in.

Run from the repository root, in a Python environment with pygplates and gprm:
    python build/build_data.py            (export)
    python build/build_data.py --check    (export, then compare the
        page's rotation maths with pygplates at random plates and ages)
"""
import json
import math
import random
import sys
from pathlib import Path

import numpy as np
import pygplates
from gprm.datasets import Reconstructions

OUT = Path(__file__).parent.parent / 'data'

MODELS = {
    'merdith2021': dict(fetch='fetch_Merdith2021', max_age=1000,
                        name='Merdith et al. (2021)',
                        cite='Merdith, A.S. et al. 2021. Extending full-plate tectonic models into deep time: '
                             'linking the Neoproterozoic and the Phanerozoic. Earth-Science Reviews 214, 103477. '
                             'doi:10.1016/j.earscirev.2020.103477'),
    'cao2024': dict(fetch='fetch_Cao2024', max_age=1800,
                    name='Cao et al. (2024)',
                    cite='Cao, X. et al. 2024. A deep-time plate tectonic model for the past 1.8 billion years '
                         '(built on Merdith et al. 2021 for 0-1000 Ma). Geoscience Frontiers 15, 101922. '
                         'doi:10.1016/j.gsf.2024.101922'),
    'scotese2008': dict(fetch='fetch_Scotese', max_age=1100,
                        name='Scotese (2008), PALEOMAP',
                        cite='Scotese, C.R. 2008. PALEOMAP Project rotation model, as distributed with '
                             'Cao, W. et al. 2018 (supplementary material), Earth and Planetary Science Letters.'),
}

# Coastlines: Merdith 2021's own file (gprm keeps it in the Muller 2022 download) and Cao 2024's
# own. Scotese 2008 has none in gprm, so it gets Cao 2024's shapes split onto its plates.
MERDITH_COASTS = 'fetch_Muller2022'   # its coastlines_files include shapes_coastlines_Merdith_etal
DECIMATE_DRAW_KM = 25   # drop drawing vertices closer than this to the last one kept
DECIMATE_PLATE_KM = 3   # the same, for the polygons used to find a location's plate


def collection(fc):
    """gprm returns a FeatureCollection or a list of them; flatten to one."""
    out = pygplates.FeatureCollection()
    for c in (fc if isinstance(fc, list) else [fc]):
        for f in c:
            out.add(f)
    return out


def ring_coords(points, min_km):
    """Lon/lat vertex list (rounded to 0.01 degree), dropping vertices closer than min_km."""
    xyz = np.array([p.to_xyz() for p in points])
    keep = [0]
    for i in range(1, len(xyz)):
        if np.degrees(np.arccos(np.clip(xyz[i] @ xyz[keep[-1]], -1, 1))) * 111.2 >= min_km:
            keep.append(i)
    out = []
    for i in keep:
        lat, lon = points[i].to_lat_lon()
        out += [round(lon, 2), round(lat, 2)]
    return out


def geometries(feature, min_km):
    rings = []
    for g in feature.get_geometries():
        if isinstance(g, pygplates.PolygonOnSphere):
            r = ring_coords(list(g.get_exterior_ring_points()), min_km)
            if len(r) >= 8:   # at least 4 vertices left
                rings.append(r)
        elif isinstance(g, pygplates.PolylineOnSphere):
            r = ring_coords(list(g.get_points()), min_km)
            if len(r) >= 4:
                rings.append(r)
    return rings


def begin_age(feature):
    b = feature.get_valid_time()[0]
    return None if math.isinf(b) else round(float(b), 1)


def export_features(fc, min_km):
    out = []
    for f in fc:
        rings = geometries(f, min_km)
        if rings:
            rec = {'p': f.get_reconstruction_plate_id(), 'b': begin_age(f), 'g': rings}
            end = f.get_valid_time()[1]
            if not math.isinf(end) and end > 0:
                rec['e'] = round(float(end), 1)   # gone before the present day
            out.append(rec)
    return out


def export_rotations(model):
    """Every enabled pole: {moving plate: [[fixed plate, [[age, w, x, y, z], ...]], ...]}.

    Each sequence is kept in file order; the page interpolates between neighbouring poles
    the way GPlates does (spherical interpolation of the two finite rotations)."""
    seqs = {}
    for fc in (model.rotation_files or []):
        for f in pygplates.FeatureCollection(fc):
            trp = f.get_total_reconstruction_pole()
            if not trp:
                continue
            fixed, moving, sampling = trp
            if moving == fixed or moving == 999:
                continue
            rows = []
            for s in sampling.get_enabled_time_samples():
                q = s.get_value().get_finite_rotation()
                lat, lon, ang = q.get_lat_lon_euler_pole_and_angle_degrees() if not q.represents_identity_rotation() else (90, 0, 0)
                w, v = quat(lat, lon, ang)
                rows.append([round(s.get_time(), 3), round(w, 7), round(v[0], 7), round(v[1], 7), round(v[2], 7)])
            if len(rows) >= 1:
                seqs.setdefault(str(moving), []).append([fixed, rows])
    return seqs


def quat(lat, lon, ang):
    la, lo, a = map(math.radians, (lat, lon, ang))
    axis = (math.cos(la) * math.cos(lo), math.cos(la) * math.sin(lo), math.sin(la))
    return math.cos(a / 2), [math.sin(a / 2) * c for c in axis]


def split_coastlines(coasts, static, rotation_model):
    parts = pygplates.partition_into_plates(
        static, rotation_model, coasts,
        properties_to_copy=[pygplates.PartitionProperty.reconstruction_plate_id,
                            pygplates.PartitionProperty.valid_time_period],
        partition_method=pygplates.PartitionMethod.split_into_plates)
    fc = pygplates.FeatureCollection()
    for f in parts:
        fc.add(f)
    return fc


# Plate boundaries: the model's
# resolved topologies, coloured by their feature type. A browser can't resolve topologies, so they
# are saved every BOUNDARY_STEP Myr and the page shows the nearest saved age.
BOUNDARY_STEP = 5
BOUNDARY_TYPES = ['SubductionZone', 'OrogenicBelt', 'MidOceanRidge', 'Transform', 'InferredPaleoBoundary']
DECIMATE_BOUNDARY_KM = 30


def export_boundaries(model, max_age):
    """{age: [[type index (-1 = other), polarity (0 none, 1 Left, 2 Right), lon/lat list], ...]}"""
    if not model.dynamic_polygons:
        return None
    out = {}
    for age in range(0, max_age + 1, BOUNDARY_STEP):
        rt, sections = [], []
        pygplates.resolve_topologies(model.dynamic_polygons, model.rotation_model, rt, float(age), sections)
        segs = []
        for s in sections:
            kind = s.get_feature().get_feature_type().get_name()
            k = BOUNDARY_TYPES.index(kind) if kind in BOUNDARY_TYPES else -1
            for sub in s.get_shared_sub_segments():
                pol = 0
                if kind == 'SubductionZone':
                    pol = {'Left': 1, 'Right': 2}.get(
                        sub.get_feature().get_enumeration(pygplates.PropertyName.gpml_subduction_polarity, 'Unknown'), 0)
                pts = ring_coords(list(sub.get_resolved_geometry().get_points()), DECIMATE_BOUNDARY_KM)
                if len(pts) >= 4:
                    segs.append([k, pol, pts])
        out[str(age)] = segs
    return out


def merdith_coasts():
    files = [f for f in Reconstructions.fetch_Muller2022().coastlines_files
             if 'shapes_coastlines_Merdith' in str(f)]
    if not files:
        import glob, os
        files = glob.glob(os.path.join(os.environ['LOCALAPPDATA'], 'gprm', 'gprm', 'Cache', 'Muller2022',
                                       'Coastlines', 'shapes_coastlines_Merdith_etal.gpmlz'))
    assert files, 'Merdith 2021 coastlines not found'
    return collection([pygplates.FeatureCollection(str(f)) for f in files])


def build():
    OUT.mkdir(parents=True, exist_ok=True)
    cao_coasts = collection(Reconstructions.fetch_Cao2024().coastlines)
    index = []
    for key, spec in MODELS.items():
        m = getattr(Reconstructions, spec['fetch'])()
        static = collection(m.static_polygons)
        conts = collection(m.continent_polygons) if m.continent_polygons else static
        if key == 'cao2024':
            coasts = cao_coasts
        elif key == 'merdith2021':
            coasts = merdith_coasts()
        else:
            coasts = split_coastlines(cao_coasts, static, m.rotation_model)
        data = {
            'key': key, 'name': spec['name'], 'cite': spec['cite'], 'max_age': spec['max_age'],
            'rotations': export_rotations(m),
            'plates': export_features(static, DECIMATE_PLATE_KM),
            'continents': export_features(conts, DECIMATE_DRAW_KM),
            'coastlines': export_features(coasts, DECIMATE_DRAW_KM),
        }
        path = OUT / f'{key}.json'
        path.write_text(json.dumps(data, separators=(',', ':')))
        print(f'{key}: {path.stat().st_size / 1e6:.1f} MB, {len(data["plates"])} plate polygons, '
              f'{len(data["continents"])} continents, {len(data["coastlines"])} coastlines')
        bounds = export_boundaries(m, spec['max_age'])
        if bounds:
            bpath = OUT / f'{key}-boundaries.json'
            bpath.write_text(json.dumps({'step': BOUNDARY_STEP, 'types': BOUNDARY_TYPES, 'ages': bounds},
                                        separators=(',', ':')))
            print(f'{key}: boundaries {bpath.stat().st_size / 1e6:.1f} MB')
        data['boundaries'] = bool(bounds)
        index.append({k: data[k] for k in ('key', 'name', 'cite', 'max_age', 'boundaries')})
    (OUT / 'models.json').write_text(json.dumps(index, indent=1))


# --- check: the page's rotation maths (re-implemented here exactly as in the page) against pygplates

def qmul(a, b):
    w1, x1, y1, z1 = a
    w2, x2, y2, z2 = b
    return (w1*w2 - x1*x2 - y1*y2 - z1*z2, w1*x2 + x1*w2 + y1*z2 - z1*y2,
            w1*y2 - x1*z2 + y1*w2 + z1*x2, w1*z2 + x1*y2 - y1*x2 + z1*w2)


def slerp(a, b, f):
    d = sum(i*j for i, j in zip(a, b))
    if d < 0:
        b, d = tuple(-i for i in b), -d
    if d > 0.9999999:
        r = tuple(i + f*(j - i) for i, j in zip(a, b))
    else:
        th = math.acos(d)
        s1, s2 = math.sin((1-f)*th) / math.sin(th), math.sin(f*th) / math.sin(th)
        r = tuple(s1*i + s2*j for i, j in zip(a, b))
    n = math.sqrt(sum(i*i for i in r))
    return tuple(i/n for i in r)


def relative(rot, plate, t):
    for fixed, rows in rot.get(str(plate), []):
        for (t0, *q0), (t1, *q1) in zip(rows, rows[1:]):
            lo, hi = min(t0, t1), max(t0, t1)
            if lo <= t <= hi:
                f = 0 if t1 == t0 else (t - t0) / (t1 - t0)
                return fixed, slerp(tuple(q0), tuple(q1), f)
    return None, (1, 0, 0, 0)


def total(rot, plate, t):
    """Rotation of a plate at age t relative to the spin axis (plate 0). As in GPlates, if any
    plate in the chain has no pole covering t, the chain is broken and the answer is no
    rotation (the location stays at its present-day position)."""
    q = (1, 0, 0, 0)
    for _ in range(60):
        if plate == 0:
            return q
        fixed, r = relative(rot, plate, t)
        if fixed is None:
            return (1, 0, 0, 0)
        q, plate = qmul(r, q), fixed
    return (1, 0, 0, 0)


def rotate(q, lat, lon):
    la, lo = math.radians(lat), math.radians(lon)
    v = (0, math.cos(la)*math.cos(lo), math.cos(la)*math.sin(lo), math.sin(la))
    qc = (q[0], -q[1], -q[2], -q[3])
    _, x, y, z = qmul(qmul(q, v), qc)
    return math.degrees(math.asin(max(-1, min(1, z)))), math.degrees(math.atan2(y, x))


def check():
    random.seed(1)
    for key, spec in MODELS.items():
        m = getattr(Reconstructions, spec['fetch'])()
        data = json.loads((OUT / f'{key}.json').read_text())
        rot = data['rotations']
        plates = sorted({f['p'] for f in data['plates']})
        worst, errs = 0, []
        for _ in range(3000):
            p, t = random.choice(plates), round(random.uniform(0, spec['max_age']), 1)
            lat, lon = random.uniform(-80, 80), random.uniform(-180, 180)
            a = rotate(total(rot, p, t), lat, lon)
            b = (m.rotation_model.get_rotation(t, p) * pygplates.PointOnSphere(lat, lon)).to_lat_lon()
            d = pygplates.GeometryOnSphere.distance(pygplates.PointOnSphere(*a), pygplates.PointOnSphere(*b)) * 6371
            errs.append(d)
            worst = max(worst, d)
        errs = np.array(errs)
        print(f'{key}: page vs pygplates over 3000 random plate/age/point: median {np.median(errs):.3f} km, '
              f'99th percentile {np.percentile(errs, 99):.2f} km, worst {worst:.1f} km, '
              f'{(errs > 1).sum()} cases over 1 km')


if __name__ == '__main__':
    build()
    if '--check' in sys.argv:
        check()
