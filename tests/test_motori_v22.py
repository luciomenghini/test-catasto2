# -*- coding: utf-8 -*-
"""Test automatici dei motori di calcolo della v22 (nessuna interfaccia grafica richiesta).

Esecuzione:  python -m pytest -q tests
"""
import os
import sys
import xml.etree.ElementTree as ET

import numpy as np
import pytest
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import Scarica_point_cloud_LAS_only_v22 as E  # noqa: E402

laspy = pytest.importorskip("laspy")

CLEARANCE_PARAMS = dict(
    xmin=-7.5, xmax=7.5, seed_halfwidth=1.25, cell=0.10, percentile=10, ransac=0.08, max_step=0.12, max_slope=0.20,
    model_tolerance=0.20, gap_cells=2, vehicle_enabled=True, vehicle_width=2.55, margin=0.15,
    vehicle_mode="Posizione ottimale", center_step=0.05, hmin=1.5, hmax=10.0, obstacle_bin=0.10, min_points=2,
    persistence=1, persistence_tolerance=0.5, bridge_gaps=True, bridge_max_gap=1.2, bridge_max_dz=0.18,
    detection_mode="Automatico da traiettoria")


# ----------------------------------------------------------------------------- utilita
def test_parse_helpers():
    assert E.parse_float(" 0,5 ") == 0.5
    assert E.parse_int("3") == 3
    with pytest.raises(ValueError):
        E.parse_int("2.5")
    assert E.parse_class_list("7, 18") == frozenset({7, 18})
    assert E.parse_class_list("3-5;9") == frozenset({3, 4, 5, 9})
    assert E.parse_class_list("") == frozenset()
    with pytest.raises(ValueError):
        E.parse_class_list("300")


@pytest.mark.parametrize("columns, expected", [
    (["Easting", "Northing", "Height"], ["Easting", "Northing", "Height"]),
    (["Index", "GPSTime", "X", "Y", "Z"], ["X", "Y", "Z"]),
    (["X [m]", "Y [m]", "Z [m]"], ["X [m]", "Y [m]", "Z [m]"]),
    (["E", "N", "H"], ["E", "N", "H"]),
    (["Time", "Est", "Nord", "Quota"], ["Est", "Nord", "Quota"]),
    (["x", "y", "z", "heading"], ["x", "y", "z"]),
])
def test_find_coord_columns(columns, expected):
    assert E.find_coord_columns(columns) == expected


def test_read_trajectory_csv_decimal_comma(tmp_path):
    path = tmp_path / "traj.csv"
    path.write_text("Time;Easting;Northing;Height\n1;500000,10;4500000,20;100,5\n2;500010,10;4500000,30;100,6\n")
    data, _df, columns = E.read_trajectory_csv(str(path))
    assert columns == ["Easting", "Northing", "Height"]
    assert np.allclose(data[0], [500000.1, 4500000.2, 100.5])


# ----------------------------------------------------------------------------- geometria
def _sinuous_trajectory(slope=0.0, length=600.0):
    t = np.linspace(0, length, 1201)
    return np.column_stack((t, 30 * np.sin(t / 80), 100 + slope * t))


def test_profile_positions_planimetric_and_unit_normals():
    profiles = E.compute_profile_positions(_sinuous_trajectory(slope=0.2), 10.0, 20.0)
    assert profiles
    for p in profiles:
        assert np.isclose(np.linalg.norm(p['normal_2d']), 1.0)
        assert np.isclose(np.linalg.norm(p['end_point_2d'] - p['start_point_2d']), 20.0)
    chainages = np.array([p['chainage'] for p in profiles])
    assert np.allclose(np.diff(chainages), 10.0)


def _random_cloud(n=300_000, seed=1):
    rng = np.random.default_rng(seed)
    x = rng.uniform(0, 600, n)
    y = 30 * np.sin(x / 80) + rng.uniform(-15, 15, n)
    z = 100 + rng.normal(0, 0.05, n)
    i = rng.integers(0, 255, n)
    return np.column_stack((x, y, z, i)).astype(float)


def _bruteforce_strip(cloud, profile, width, thickness):
    d = cloud[:, :2] - profile['origin'][:2]
    t = profile['tangent'][:2]
    along = d[:, 0] * t[0] + d[:, 1] * t[1]
    across = -d[:, 0] * t[1] + d[:, 1] * t[0]
    mask = (np.abs(along) < thickness / 2) & (np.abs(across) < width / 2)
    return np.column_stack((across[mask], cloud[mask, 2], cloud[mask, 3]))


def _sorted_rows(a):
    return a[np.lexsort(a.T[::-1])] if len(a) else a


def test_ram_extraction_matches_bruteforce():
    cloud = _random_cloud()
    tree = cKDTree(np.ascontiguousarray(cloud[:, :2]))
    profiles = E.compute_profile_positions(_sinuous_trajectory(), 10.0, 20.0)
    indices = list(range(len(profiles)))
    result = E.extract_profiles_ram(cloud, tree, profiles, indices, 20.0, 0.5)
    for idx in indices:
        expected = _bruteforce_strip(cloud, profiles[idx], 20.0, 0.5)
        assert np.allclose(_sorted_rows(result[idx]), _sorted_rows(expected))


def _write_las(path, cloud, crs=None):
    header = laspy.LasHeader(point_format=3, version='1.2')
    header.scales = [0.001, 0.001, 0.001]
    header.offsets = [float(np.floor(cloud[:, 0].min())), float(np.floor(cloud[:, 1].min())), 0.0]
    if crs is not None:
        header.add_crs(crs)
    las = laspy.LasData(header)
    las.x, las.y, las.z = cloud[:, 0], cloud[:, 1], cloud[:, 2]
    las.intensity = cloud[:, 3].astype(np.uint16)
    las.write(str(path))


def test_low_ram_matches_ram(tmp_path):
    cloud = _random_cloud(200_000, seed=3)
    path = tmp_path / "cloud.las"
    _write_las(path, cloud)
    stored = laspy.read(str(path))
    cloud = np.column_stack((stored.x, stored.y, stored.z, stored.intensity)).astype(float)
    profiles = E.compute_profile_positions(_sinuous_trajectory(), 10.0, 20.0)
    indices = list(range(len(profiles)))
    ram = E.extract_profiles_ram(cloud, cKDTree(cloud[:, :2]), profiles, indices, 20.0, 0.5)
    sink = E.SpoolSink(str(tmp_path))
    files = [{'path': str(path), 'bbox': [cloud[:, 0].min(), cloud[:, 1].min(), cloud[:, 0].max(), cloud[:, 1].max()]}]
    E.extract_profiles_low_ram(files, profiles, indices, 20.0, 0.5, sink, chunk_size=50_000)
    sink.close()
    for idx in indices:
        assert np.allclose(_sorted_rows(sink.read(idx)), _sorted_rows(ram[idx]))


def test_low_ram_reprojection_matches_full_transform(tmp_path):
    pyproj = pytest.importorskip("pyproj")
    to33 = pyproj.Transformer.from_crs(32632, 32633, always_xy=True)
    to32 = pyproj.Transformer.from_crs(32633, 32632, always_xy=True)
    rng = np.random.default_rng(5)
    n = 150_000
    s = rng.uniform(0, 300, n)
    x32 = 760000 + s
    y32 = 4800000 + 20 * np.sin(s / 60) + rng.uniform(-15, 15, n)
    x33, y33 = to33.transform(x32, y32)
    path = tmp_path / "cloud33.las"
    _write_las(path, np.column_stack((x33, y33, 200 + rng.normal(0, 0.05, n), rng.integers(0, 255, n))))
    stored = laspy.read(str(path))
    tx, ty, tz = to32.transform(np.asarray(stored.x), np.asarray(stored.y), np.asarray(stored.z))
    reference = np.column_stack((tx, ty, tz, stored.intensity)).astype(float)
    t = np.linspace(0, 300, 301)
    profiles = E.compute_profile_positions(np.column_stack((760000 + t, 4800000 + 20 * np.sin(t / 60),
                                                            np.full_like(t, 200.0))), 10.0, 20.0)
    collected = {}
    files = [{'path': str(path), 'bbox': [tx.min(), ty.min(), tx.max(), ty.max()]}]
    E.extract_profiles_low_ram(files, profiles, list(range(len(profiles))), 20.0, 0.5,
                               lambda i, d: collected.setdefault(i, []).append(d),
                               transformers={str(path): to32}, chunk_size=40_000)
    for idx, profile in enumerate(profiles):
        expected = _bruteforce_strip(reference, profile, 20.0, 0.5)
        got = np.concatenate(collected[idx]) if idx in collected else E.EMPTY_PROFILE
        assert np.allclose(_sorted_rows(got), _sorted_rows(expected))


# ----------------------------------------------------------------------------- DXF
def test_dxf_roundtrip_and_dedupe(tmp_path):
    rng = np.random.default_rng(2)
    data = np.column_stack((rng.uniform(-10, 10, 5000), rng.uniform(100, 105, 5000), rng.uniform(0, 100, 5000)))
    data = np.vstack((data, data[:100]))  # duplicati
    path = tmp_path / "sezione.dxf"
    E.write_point_dxf(str(path), data)
    assert "AC1009" in path.read_text()[:200]
    points = E.read_section_dxf(str(path))
    assert np.array_equal(points, np.unique(np.round(data[:, :2], 6), axis=0))


def test_plan_dxf_is_not_read_as_section(tmp_path):
    profiles = E.compute_profile_positions(_sinuous_trajectory(), 50.0, 20.0)
    path = tmp_path / "planimetria_sezioni.dxf"
    E.write_plan_dxf(str(path), _sinuous_trajectory(), profiles)
    assert E.fast_read_point_dxf(str(path)) is None
    ezdxf = pytest.importorskip("ezdxf")
    from ezdxf import recover
    doc, auditor = recover.readfile(str(path))
    assert not auditor.errors
    assert len(doc.modelspace().query("LINE")) == len(profiles)


# ----------------------------------------------------------------------------- altezze libere
def _section(bridge_height=None, seed=0):
    rng = np.random.default_rng(seed)
    x = rng.uniform(-9, 9, 30000)
    z = 100 + 0.02 * x + rng.normal(0, 0.01, 30000)
    if bridge_height is not None:
        bx = rng.uniform(-9, 9, 3000)
        x = np.r_[x, bx]
        z = np.r_[z, 100 + 0.02 * bx + bridge_height + rng.normal(0, 0.01, 3000)]
    return E.dedupe_points_2d(np.column_stack((x, z)))


def test_clearance_detects_bridge_height():
    result = E.analyze_clearance_points(_section(4.8), CLEARANCE_PARAMS, "ponte.dxf")
    assert result["status"] == "OK"
    assert abs(result["vehicle"][0] - 4.8) < 0.08
    free = E.analyze_clearance_points(_section(None), CLEARANCE_PARAMS, "libera.dxf")
    assert free["status"] == "LIBERO" and np.isinf(free["vehicle"][0])


def _reference_persistence(results, p):  # regola originale della v20 (O(n^2))
    required = p["persistence"]
    if required <= 1:
        return
    finite = [i for i, r in enumerate(results) if r.get("vehicle") and np.isfinite(r["vehicle"][0])]
    valid = set()
    for i in finite:
        h = results[i]["vehicle"][0]
        run = [i]
        j = i - 1
        while j >= 0 and results[j].get("vehicle") and np.isfinite(results[j]["vehicle"][0]) \
                and abs(results[j]["vehicle"][0] - h) <= p["persistence_tolerance"]:
            run.append(j)
            j -= 1
        j = i + 1
        while j < len(results) and results[j].get("vehicle") and np.isfinite(results[j]["vehicle"][0]) \
                and abs(results[j]["vehicle"][0] - h) <= p["persistence_tolerance"]:
            run.append(j)
            j += 1
        if len(run) >= required:
            valid.update(run)
    for i in finite:
        if i not in valid:
            results[i]["persistent"] = False
            results[i]["status"] = "OSTACOLO ISOLATO"


def test_persistence_matches_reference():
    rng = np.random.default_rng(7)
    for _ in range(300):
        n = int(rng.integers(1, 60))
        values = rng.choice([4.0, 4.2, 4.4, 4.6, 5.0, np.inf, np.nan], n) + rng.normal(0, 0.05, n) * (rng.random(n) < 0.5)

        def make():
            return [{"vehicle": None if np.isnan(v) else (float(v), 0.0, 0.0, 0.0), "status": "OK", "persistent": True}
                    for v in values]
        a, b = make(), make()
        p = {"persistence": int(rng.integers(1, 6)), "persistence_tolerance": float(rng.choice([0.1, 0.25, 0.5]))}
        _reference_persistence(a, p)
        E.apply_longitudinal_persistence(b, p)
        assert [r["status"] for r in a] == [r["status"] for r in b]


def test_clearance_batch_with_threads(tmp_path):
    files = []
    for k, height in enumerate([None, 4.6, 4.7, None]):
        path = tmp_path / f"profilo_{k + 1:04d}.dxf"
        E.write_point_dxf(str(path), _section(height, seed=k))
        files.append(str(path))
    results, mode = E.run_clearance_batch(files, CLEARANCE_PARAMS, use_processes=False)
    assert "thread" in mode
    assert [r["status"] for r in results] == ["LIBERO", "OK", "OK", "LIBERO"]


def test_kml_is_valid_xml():
    nodes = [{'result': {'file': f'p{k}.dxf', 'obstacle_class': 'X & Y', 'status': 'OK'}, 'height': h,
              'lon': 12 + k * 1e-4, 'lat': 43.0, 'x': k * 10.0, 'y': 0.0, 'crit_lon': np.nan, 'crit_lat': np.nan}
             for k, h in enumerate([np.inf, np.inf, 4.3, 4.31, 5.2, np.inf])]
    xml, runs = E.build_clearance_kml(nodes, "Prova <SS16> & test")
    root = ET.fromstring(xml)
    assert runs >= 3
    ns = {"k": "http://www.opengis.net/kml/2.2"}
    assert len(root.findall(".//k:Point", ns)) == 3


# ----------------------------------------------------------------------------- scrittura profili
@pytest.mark.parametrize("export_type, ext", [("Dati Geometrici (DXF)", ".dxf"), ("Dati Geometrici (CSV)", ".csv"),
                                              ("Dati Geometrici (LAS)", ".las"), ("Immagine", ".png")])
def test_profile_writer_formats(tmp_path, export_type, ext):
    profiles = E.compute_profile_positions(_sinuous_trajectory(), 10.0, 20.0)
    rng = np.random.default_rng(4)
    data = np.column_stack((rng.uniform(-10, 10, 2000), rng.uniform(100, 105, 2000), rng.uniform(0, 100, 2000)))
    options = dict(export_type=export_type, use_color=True, colormap="viridis", image_format=".png",
                   point_size=0.5, dpi=50, bg_color="transparent", point_color="black",
                   intensity_limits=(0, 100), title=True, show_axes=True, route_reference="SS16", parallel=False)
    with E.ProfileWriter(str(tmp_path), options, 20.0, profiles, 2) as writer:
        writer.write(0, data)
        writer.write(1, E.EMPTY_PROFILE)  # le sezioni vuote non producono file
    assert writer.written == 1
    assert (tmp_path / f"profilo_0001{ext}").exists()
    assert not (tmp_path / f"profilo_0002{ext}").exists()
