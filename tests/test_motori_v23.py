# -*- coding: utf-8 -*-
"""Test automatici dei motori di calcolo della v23 (nessuna interfaccia grafica richiesta).

Esecuzione:  python -m pytest -q tests
"""
import os
import sys
import xml.etree.ElementTree as ET

import numpy as np
import pytest
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import Scarica_point_cloud_LAS_only_v23 as E  # noqa: E402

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


# ----------------------------------------------------------------------------- georeferenziazione (v22.1)
def _export_dxf_sections(tmp_path, with_metadata=True):
    """Esporta 6 sezioni DXF con ProfileWriter come fa l'estrazione."""
    profiles = E.compute_profile_positions(_sinuous_trajectory(), 10.0, 20.0)
    options = dict(export_type="Dati Geometrici (DXF)", route_fields={"nome_strada": "SS16 Città", "km_iniziale": "10",
                   "km_finale": "12"}, thickness=0.5, crs_label="EPSG:32632", timestamp="2026-11-25 10:00:00")
    with E.ProfileWriter(str(tmp_path), options, 20.0, profiles, 6) as writer:
        for idx in range(6):
            writer.write(idx, np.column_stack((np.linspace(-9, 9, 50), np.full(50, 100.0), np.zeros(50))))
    if not with_metadata:
        for idx in range(6):
            path = tmp_path / f"profilo_{idx + 1:04d}.dxf"
            lines = path.read_text().split("\n")
            start = lines.index("SECTION") - 1
            path.write_text("\n".join(lines[start:]))
    return profiles


def test_dxf_metadata_roundtrip(tmp_path):
    profiles = _export_dxf_sections(tmp_path)
    path = tmp_path / "profilo_0003.dxf"
    meta = E.read_section_metadata(str(path))
    assert meta["profilo"] == "3" and meta["crs"] == "EPSG:32632" and meta["strada"] == "SS16 Città"
    geom = E.section_geometry_from_metadata(meta)
    assert np.allclose(geom["origin"][:2], profiles[2]["origin"][:2])
    assert np.allclose(geom["normal"], profiles[2]["normal_2d"])
    assert np.isclose(geom["chainage"], profiles[2]["chainage"])
    assert E.fast_read_point_dxf(str(path)).shape == (50, 2)  # i commenti non disturbano la lettura
    ezdxf = pytest.importorskip("ezdxf")
    from ezdxf import recover
    doc, auditor = recover.readfile(str(path))
    assert not auditor.errors and len(doc.modelspace().query("POINT")) == 50
    assert ezdxf.readfile(str(path)).modelspace().query("POINT")


def test_critical_point_coordinates_from_metadata(tmp_path):
    profiles = _export_dxf_sections(tmp_path)
    result = {"file": "profilo_0002.dxf", "vehicle": (4.5, 0.0, 2.0, 104.5),
              "section_meta": E.read_section_metadata(str(tmp_path / "profilo_0002.dxf"))}
    E.apply_section_geometry(result, E.section_geometry_from_metadata(result["section_meta"]))
    expected = profiles[1]["origin"][:2] + profiles[1]["normal_2d"] * 2.0
    assert np.allclose((result["critical_map_x"], result["critical_map_y"]), expected)
    assert result["coord_source"] == "metadati DXF" and result["profile_index"] == 1


def test_coordinate_report_v22_and_v20(tmp_path):
    profiles = E.compute_profile_positions(_sinuous_trajectory(), 10.0, 20.0)[:8]
    rows = [{'profilo': i + 1, 'origine_x': p['origin'][0], 'origine_y': p['origin'][1], 'origine_z': p['origin'][2],
             'punti': 10, 'progressiva_m': p['chainage'], 'azimut_gradi': p['azimuth_deg'],
             'inizio_x': p['start_point_2d'][0], 'inizio_y': p['start_point_2d'][1],
             'fine_x': p['end_point_2d'][0], 'fine_y': p['end_point_2d'][1],
             'longitudine_wgs84': np.nan, 'latitudine_wgs84': np.nan, 'crs': 'EPSG:32632'}
            for i, p in enumerate(profiles)]
    options = dict(report_delimiter=';', report_format='.txt', route_fields={}, route_reference='')
    E.ProfileExtractorApp._write_coordinate_report(options, rows, str(tmp_path))
    geoms, _ = E.read_coordinate_report(str(tmp_path))
    assert np.allclose(geoms[4]["normal"], profiles[3]["normal_2d"]) and geoms[4]["crs"] == "EPSG:32632"
    # formato v20: solo origini, separatore ';' e virgola decimale -> normale dalle sezioni adiacenti
    old = tmp_path / "v20"
    old.mkdir()
    _pd = pytest.importorskip("pandas")
    _pd.DataFrame([{k: r[k] for k in ('profilo', 'origine_x', 'origine_y', 'origine_z', 'punti')} for r in rows]).to_csv(
        old / "report_coordinate.txt", sep=';', decimal=',', index=False)
    geoms, _ = E.read_coordinate_report(str(old))
    assert set(geoms) == set(range(1, 9))
    assert np.allclose(geoms[4]["normal"], profiles[3]["normal_2d"], atol=0.02)


def test_csv_rows_and_kml_nodes_carry_coordinates_and_metadata(tmp_path):
    _export_dxf_sections(tmp_path)
    result = {"file": "profilo_0002.dxf", "vehicle": (4.5, 0.3, 2.0, 104.5), "status": "OK",
              "obstacle_class": "OSTACOLO PERSISTENTE", "filter_reason": "Continuità", "persistent": True,
              "section_meta": E.read_section_metadata(str(tmp_path / "profilo_0002.dxf"))}
    E.apply_section_geometry(result, E.section_geometry_from_metadata(result["section_meta"]))
    ctx = {"route": {"nome_strada": "", "km_iniziale": "", "km_finale": ""}, "crs_text": ""}
    row = E.clearance_csv_rows([result], ctx)[0]
    assert list(row) == [c[0] for c in E.CLEARANCE_COLUMNS]
    for column in ("coordinata_x_asse", "coordinata_y_asse", "progressiva_m", "x_inizio_sezione",
                   "y_fine_sezione", "x_ostacolo_critico_mappa", "azimut_asse_gradi"):
        assert np.isfinite(row[column]), column
    assert row["crs_asse"] == "EPSG:32632" and row["nome_strada"] == "SS16 Città"
    assert row["fonte_coordinate"] == "metadati DXF" and row["indice_profilo"] == 2
    nodes = [{"result": result, "row": 1, "height": 4.5, "lon": 9.0, "lat": 45.0, "x": 0.0, "y": 0.0,
              "crit_lon": 9.00001, "crit_lat": 45.0},
             {"result": {"file": "profilo_0003.dxf", "vehicle": (np.inf, 0, np.nan, np.nan), "status": "LIBERO"},
              "row": 2, "height": np.inf, "lon": 9.0001, "lat": 45.0, "x": 10.0, "y": 0.0,
              "crit_lon": np.nan, "crit_lat": np.nan}]
    xml, _runs = E.build_clearance_kml(nodes, "Prova", ctx, [("Strada", "SS16 Città")])
    ns = {"k": "http://www.opengis.net/kml/2.2"}
    root = ET.fromstring(xml)
    folder = [f for f in root.iter("{http://www.opengis.net/kml/2.2}Folder")
              if f.find("k:name", ns).text == "Nodi critici"][0]
    placemarks = folder.findall("k:Placemark", ns)
    assert len(placemarks) == 1 and placemarks[0].find("k:name", ns).text == "4.50 m"
    data = {d.get("name"): d.find("k:value", ns).text for d in placemarks[0].iter("{http://www.opengis.net/kml/2.2}Data")}
    assert data["altezza_transitabile_m"] == "4.500"
    assert data["classe_ostacolo"] == "OSTACOLO PERSISTENTE" and data["fascia_altezza"] == "4,50 - 5,00 m"
    assert data["nome_strada"] == "SS16 Città" and data["crs_asse"] == "EPSG:32632"
    assert "coordinata_x_asse" in data and "x_ostacolo_critico_mappa" in data and "progressiva_m" in data
    assert "Altezza libera critica: 4.500 m" in xml


# ----------------------------------------------------------------------------- motore v23: piano viabile e mezzo
V23 = dict(CLEARANCE_PARAMS, detection_mode=E.ROAD_METHOD_NEW, required_height=4.5, vertical_margin=0.10)


def _road_section(edge="cordolo", truck=False, noise=False, overhead=None, seed=0):
    """Carreggiata -5,25..1,75 m con segnaletica; bordi a cordolo (marciapiede +15 cm) o a raso
    (area pavimentata alla stessa quota, distinguibile solo per intensità)."""
    rng = np.random.default_rng(seed)
    L, R = -5.25, 1.75
    xs, zs, its = [], [], []

    def add(x, z, i):
        xs.append(np.asarray(x, float)); zs.append(np.asarray(z, float)); its.append(np.asarray(i, float))
    x = rng.uniform(L, R, 2400)
    if truck:
        x = x[~((x > -5.0) & (x < -2.2))]
    add(x, 100 + rng.normal(0, 0.008, len(x)), 35 * rng.normal(1, 0.1, len(x)))
    for xm in (L + 0.15, -1.75, R - 0.15):
        m = rng.uniform(xm - 0.07, xm + 0.07, 80)
        add(m, 100 + rng.normal(0, 0.008, 80), np.full(80, 180.0))
    for a, b in ((L - 2.0, L), (R, R + 2.0)):
        s = rng.uniform(a, b, 700)
        add(s, 100 + (0.15 if edge == "cordolo" else 0.0) + rng.normal(0, 0.008, 700), 90 * rng.normal(1, 0.1, 700))
    if truck:
        add(rng.uniform(-4.6, -4.5, 300), rng.uniform(100.9, 103.6, 300), np.full(300, 60.0))
        add(rng.uniform(-4.6, -2.2, 300), rng.uniform(103.5, 103.6, 300), np.full(300, 60.0))
        add(rng.uniform(-2.3, -2.2, 300), rng.uniform(100.3, 103.6, 300), np.full(300, 60.0))
    if noise:
        add(rng.uniform(-1, 1, 3), rng.uniform(103.0, 103.05, 3), np.full(3, 20.0))
    if overhead == "cavo":
        cx = np.arange(-8, 5, 0.25)
        add(cx, 104.4 + 0.003 * cx ** 2, np.full(len(cx), 80.0))
    elif overhead == "ponte":
        add(rng.uniform(-9, 6, 3000), rng.uniform(104.4, 105.4, 3000), np.full(3000, 80.0))
    return np.column_stack((np.concatenate(xs), np.concatenate(zs))), np.concatenate(its)


def test_v23_road_stops_at_curb_and_at_flush_edge_with_intensity():
    pts, inten = _road_section("cordolo")
    r = E.analyze_clearance_points(pts, V23, "s", intensity=None)  # il cordolo si vede anche senza intensità
    assert abs(r["road_left"] + 5.25) <= 0.15 and abs(r["road_right"] - 1.75) <= 0.15
    assert "cordolo" in r["stop_right"]
    pts, inten = _road_section("raso")
    r_geo = E.analyze_clearance_points(pts, V23, "s", intensity=None)
    r_int = E.analyze_clearance_points(pts, V23, "s", intensity=inten)
    assert r_geo["road_right"] > 3.0  # a raso la sola geometria non trova il bordo
    assert abs(r_int["road_left"] + 5.25) <= 0.15 and abs(r_int["road_right"] - 1.75) <= 0.15
    assert "intensità" in r_int["stop_right"] and r_int["intensity_used"]


def test_v23_vehicle_and_noise_are_excluded_cable_is_kept():
    pts, inten = _road_section(truck=True, noise=True, seed=2)
    r = E.analyze_clearance_points(pts, dict(V23, vehicle_enabled=False), "s", intensity=inten)
    assert np.isinf(r["vehicle"][0]) and r["verdict"] == E.VERDICT_PASS
    assert "veicoli" in r["excluded_summary"] and "rumore" in r["excluded_summary"]
    assert r["road_left"] <= -4.5  # l'impronta del camion fa parte del piano
    assert np.isfinite(r["height_unfiltered"]) and r["height_unfiltered"] < 3.0  # senza filtri sarebbe un ostacolo
    pts, inten = _road_section(overhead="cavo", seed=3)
    r = E.analyze_clearance_points(pts, dict(V23, vehicle_enabled=False), "s", intensity=inten)
    assert abs(r["vehicle"][0] - 4.4) <= 0.05 and r["obstacle_class"] == "CAVO / LINEA AEREA"
    assert r["verdict"] == E.VERDICT_FAIL


def test_v23_transit_verdict():
    assert E.transit_verdict({"vehicle": (4.65, 0, 0, 0)}, 4.5, 0.10) == (E.VERDICT_PASS, pytest.approx(0.15))
    assert E.transit_verdict({"vehicle": (4.55, 0, 0, 0)}, 4.5, 0.10)[0] == E.VERDICT_LIMIT
    assert E.transit_verdict({"vehicle": (4.40, 0, 0, 0)}, 4.5, 0.10)[0] == E.VERDICT_FAIL
    assert E.transit_verdict({"vehicle": (np.inf, 0, np.nan, np.nan)}, 4.5, 0.10)[0] == E.VERDICT_PASS
    assert E.transit_verdict({"vehicle": None, "status": "CARREGGIATA TROPPO STRETTA"}, 4.5, 0.1)[0].startswith(E.VERDICT_FAIL)
    assert E.transit_verdict({"vehicle": (4.0, 0, 0, 0)}, 0, 0.1) == ("", pytest.approx(np.nan, nan_ok=True))


def test_v23_bridge_height_and_classification():
    pts, inten = _road_section(overhead="ponte", seed=4)
    r = E.analyze_clearance_points(pts, V23, "s", intensity=inten)
    assert abs(r["vehicle"][0] - 4.4) <= 0.05
    assert r["obstacle_class"] == "STRUTTURA SULLA CARREGGIATA" and not r["false_positive_suspect"]
    assert r["verdict"] == E.VERDICT_FAIL


def test_las_and_csv_sections_with_intensity(tmp_path):
    pts, inten = _road_section("raso", seed=5)
    data = np.column_stack((pts, inten))
    profiles = E.compute_profile_positions(_sinuous_trajectory(), 10.0, 20.0)
    options = dict(export_type="Dati Geometrici (CSV)", also_las=True, thickness=0.5, crs_label="EPSG:32632",
                   route_fields={"nome_strada": "SS16", "km_iniziale": "", "km_finale": ""})
    with E.ProfileWriter(str(tmp_path), options, 20.0, profiles, 1) as writer:
        writer.write(2, data)
    las_pts, las_int, las_meta = E.read_section_file(str(tmp_path / "profilo_0003.las"))
    csv_pts, csv_int, csv_meta = E.read_section_file(str(tmp_path / "profilo_0003.csv"))
    # il LAS memorizza al millimetro: qualche punto quasi coincidente si fonde
    assert abs(len(las_pts) - len(csv_pts)) <= 0.01 * len(csv_pts) and las_int is not None and csv_int is not None
    assert las_meta["profilo"] == 3 and las_meta["crs"] == "EPSG:32632" and las_meta["strada"] == "SS16"
    geom = E.section_geometry_from_metadata(csv_meta)  # dal CSV: origine e normale dalle coordinate di mappa
    assert np.allclose(geom["origin"][:2], profiles[2]["origin"][:2], atol=1e-6)
    assert np.allclose(geom["normal"], profiles[2]["normal_2d"], atol=1e-6)
    r = E.analyze_section_file(str(tmp_path / "profilo_0003.las"), V23)
    assert r["intensity_used"] and abs(r["road_right"] - 1.75) <= 0.15
    assert E.is_section_csv(str(tmp_path / "profilo_0003.csv"))
