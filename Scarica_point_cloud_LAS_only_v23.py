# -*- coding: utf-8 -*-
"""
Estrattore di Profili da Nuvole di Punti LAS/LAZ - v22

Struttura del file
  1. Configurazione e utilita generali
  2. MOTORI di calcolo (funzioni pure, nessuna dipendenza dalla GUI):
     I/O DXF, I/O LAS/LAZ, geometria delle sezioni, estrazione RAM e Low RAM,
     altezze libere (anche multi-processo), asse da LAS, KML, rendering immagini
  3. Componenti GUI riutilizzabili (tooltip, pannelli scorrevoli)
  4. Applicazione Tkinter (ProfileExtractorApp)

I motori non dipendono da Tkinter: girano in processi separati per sfruttare tutti
i core della CPU e si possono verificare con test automatici senza interfaccia.
"""
APP_NAME = "Estrattore di Profili da Nuvole di Punti"
APP_VERSION = "23.0"

import os
import sys
import re
import glob
import json
import math
import time
import copy
import queue
import shutil
import logging
import logging.handlers
import tempfile
import threading
import subprocess
import multiprocessing
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, wait, FIRST_COMPLETED
from concurrent.futures.process import BrokenProcessPool
from xml.sax.saxutils import escape, quoteattr
from urllib.parse import quote, unquote
import xml.etree.ElementTree as ET

import numpy as np
import laspy
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, dijkstra
import matplotlib
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle

try:
    import tkinter as tk
    from tkinter import ttk, filedialog, messagebox
except ImportError:  # i motori restano utilizzabili senza GUI (test, processi di calcolo)
    tk = ttk = filedialog = messagebox = None

# Supporto CRS: verifica e trasformazione automatica
try:
    from pyproj import CRS, Transformer
except ImportError:
    CRS = None
    Transformer = None


# =============================================================================
# 1. CONFIGURAZIONE E UTILITA
# =============================================================================
SETTINGS_DIR = os.path.join(os.path.expanduser("~"), ".estrattore_profili")
SETTINGS_FILE = os.path.join(SETTINGS_DIR, "impostazioni_v23.json")
SETTINGS_FILE_V22 = os.path.join(SETTINGS_DIR, "impostazioni_v22.json")
LOG_FILE = os.path.join(SETTINGS_DIR, "estrattore.log")
LOGGER = logging.getLogger("estrattore_profili")
EMPTY_PROFILE = np.empty((0, 3), dtype=float)


class TaskCancelled(Exception):
    """Sollevata dai motori quando l'utente interrompe l'operazione."""


def setup_file_logging():
    """Registro su file (con rotazione) per diagnosticare errori dopo l'uso."""
    try:
        os.makedirs(SETTINGS_DIR, exist_ok=True)
        handler = logging.handlers.RotatingFileHandler(
            LOG_FILE, maxBytes=2_000_000, backupCount=2, encoding="utf-8")
        handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(threadName)s: %(message)s"))
        LOGGER.addHandler(handler)
        LOGGER.setLevel(logging.INFO)
    except OSError:
        pass


def _check_cancel(cancel):
    if cancel is not None and cancel.is_set():
        raise TaskCancelled()


def parse_float(text):
    """Converte un numero accettando anche la virgola decimale italiana."""
    return float(str(text).strip().replace(',', '.'))


def parse_int(text):
    value = parse_float(text)
    if not float(value).is_integer():
        raise ValueError("valore intero richiesto")
    return int(value)


def parse_class_list(text):
    """'7, 18' oppure '3-5' -> insieme di classi LAS (0-255). Vuoto -> nessuna esclusione."""
    values = set()
    for token in re.split(r'[\s,;]+', str(text).strip()):
        if not token:
            continue
        if '-' in token:
            first, last = (int(v) for v in token.split('-', 1))
            if first > last:
                raise ValueError(f"intervallo di classi non valido: {token}")
            values.update(range(first, last + 1))
        else:
            values.add(int(token))
    if any(v < 0 or v > 255 for v in values):
        raise ValueError("le classi LAS vanno da 0 a 255")
    return frozenset(values)


def _pd():
    """Import pigro di pandas: non serve ai processi di calcolo (avvio piu rapido)."""
    import pandas
    return pandas


_EZDXF = None


def _get_ezdxf():
    """Import pigro di ezdxf: serve solo per DXF non generati da questo programma."""
    global _EZDXF
    if _EZDXF is None:
        try:
            import ezdxf as module
            _EZDXF = module
        except ImportError:
            _EZDXF = False
    return _EZDXF or None


def _shutdown_executor(pool, wait=True, cancel=False):
    """shutdown() con cancel_futures solo dove disponibile (Python >= 3.9)."""
    try:
        pool.shutdown(wait=wait, cancel_futures=cancel)
    except TypeError:
        pool.shutdown(wait=wait)


def default_workers(limit=8):
    return max(1, min(limit, (os.cpu_count() or 2) - 1))


def open_folder(path):
    """Apre una cartella nel file manager del sistema."""
    try:
        if sys.platform.startswith("win"):
            os.startfile(path)  # noqa: S606 - azione richiesta dall'utente
        elif sys.platform == "darwin":
            subprocess.Popen(["open", path])
        else:
            subprocess.Popen(["xdg-open", path])
    except Exception as exc:  # pragma: no cover - dipende dal sistema
        LOGGER.warning("Impossibile aprire la cartella %s: %s", path, exc)


# =============================================================================
# 2. MOTORI DI CALCOLO
# =============================================================================

# --- 2.1 I/O DXF --------------------------------------------------------------
_DXF_ENTITIES = re.compile(rb'(?:^|\n)[ \t]*2[ \t]*\r?\n[ \t]*ENTITIES[ \t]*\r?\n')
_DXF_ENDSEC = re.compile(rb'\n[ \t]*0[ \t]*\r?\n[ \t]*ENDSEC[ \t]*(?:\r?\n|$)')


def fast_read_point_dxf(path):
    """Lettore rapido per DXF ASCII composti solo da entita POINT (come quelli generati da
    questo programma). Restituisce un array Nx2 (X, Y) oppure None se serve ezdxf.

    I record a struttura fissa vengono letti con sole operazioni C su liste di byte
    (circa 3 volte piu veloce della v21 e 30-50 volte piu veloce di ezdxf)."""
    try:
        with open(path, 'rb') as stream:
            data = stream.read()
    except OSError:
        return None
    if data.startswith(b'AutoCAD Binary DXF'):
        return None
    match = _DXF_ENTITIES.search(data)
    if match is None:
        return None
    end = _DXF_ENDSEC.search(data, match.end() - 1)
    if end is None:
        return None
    section = data[match.end():end.start() + 1]
    if b'\r' in section:
        section = section.replace(b'\r', b'')
    lines = section.split(b'\n')
    if lines and lines[-1] == b'':
        lines.pop()
    if not lines or len(lines) % 2:
        return None
    codes, values = lines[0::2], lines[1::2]
    if codes[0] != b'0' or any(c != c.strip() for c in codes[:64]):
        codes = [c.strip() for c in codes]
    n = codes.count(b'0')
    # Qualsiasi entita in spazio carta (codice 67) o geometria diversa va a ezdxf.
    if n == 0 or b'67' in codes or codes.count(b'10') != n or codes.count(b'20') != n:
        return None
    try:
        total = len(codes)
        if total % n == 0:
            k = total // n
            record = codes[:k]
            if record[0] == b'0' and record.count(b'10') == 1 and record.count(b'20') == 1:
                ix, iy = record.index(b'10'), record.index(b'20')
                if (codes[0::k].count(b'0') == n and codes[ix::k].count(b'10') == n
                        and codes[iy::k].count(b'20') == n):
                    kinds = values[0::k]
                    if kinds.count(b'POINT') != n and [v.strip() for v in kinds].count(b'POINT') != n:
                        return None
                    return np.column_stack((np.array(values[ix::k], dtype=float),
                                            np.array(values[iy::k], dtype=float)))
        starts = [i for i, c in enumerate(codes) if c == b'0']
        if {values[i].strip() for i in starts} != {b'POINT'}:
            return None
        xs = [values[i] for i, c in enumerate(codes) if c == b'10']
        ys = [values[i] for i, c in enumerate(codes) if c == b'20']
        return np.column_stack((np.array(xs, dtype=float), np.array(ys, dtype=float)))
    except ValueError:
        return None


def dedupe_points_2d(array, decimals=6, return_index=False):
    """Equivalente a np.unique(np.round(a, 6), axis=0) ma circa 3 volte piu veloce.
    return_index=True restituisce anche gli indici dei punti conservati (per gli attributi)."""
    array = np.asarray(array, dtype=float).reshape(-1, 2)
    finite = np.flatnonzero(np.isfinite(array).all(axis=1))
    array = array[finite]
    if len(array) == 0:
        return (array, finite) if return_index else array
    rounded = np.round(array, decimals)
    order = np.lexsort((rounded[:, 1], rounded[:, 0]))
    rounded = rounded[order]
    keep = np.empty(len(rounded), dtype=bool)
    keep[0] = True
    keep[1:] = np.any(rounded[1:] != rounded[:-1], axis=1)
    if return_index:
        return rounded[keep], finite[order[keep]]
    return rounded[keep]


def _read_dxf_with_ezdxf(path):
    ezdxf = _get_ezdxf()
    if ezdxf is None:
        raise RuntimeError("DXF non standard: installare ezdxf con: pip install ezdxf")
    try:
        doc = ezdxf.readfile(path)
    except Exception as exc:
        raise ValueError(f"DXF non leggibile ({os.path.basename(path)}): {exc}") from exc
    points = []
    for entity in doc.modelspace():
        kind = entity.dxftype()
        try:
            if kind == "POINT":
                q = entity.dxf.location
                points.append((float(q.x), float(q.y)))
            elif kind == "LINE":
                points.extend((float(q.x), float(q.y)) for q in (entity.dxf.start, entity.dxf.end))
            elif kind == "LWPOLYLINE":
                points.extend((float(q[0]), float(q[1])) for q in entity.get_points("xy"))
            elif kind == "POLYLINE":
                points.extend((float(v.dxf.location.x), float(v.dxf.location.y)) for v in entity.vertices)
            elif kind == "3DFACE":
                points.extend((float(getattr(entity.dxf, a).x), float(getattr(entity.dxf, a).y))
                              for a in ("vtx0", "vtx1", "vtx2", "vtx3"))
            elif kind == "MESH":
                points.extend((float(q.x), float(q.y)) for q in entity.vertices)
        except (AttributeError, TypeError, ValueError):
            continue
    if not points:
        kinds = sorted({e.dxftype() for e in doc.modelspace()})
        raise ValueError("DXF senza entita utilizzabili. Entita presenti: " +
                         (", ".join(kinds) if kinds else "nessuna"))
    return np.asarray(points, dtype=float)


def read_section_dxf(path):
    """Legge una sezione DXF (X trasversale, quota) come array Nx2 di punti distinti."""
    array = fast_read_point_dxf(path)
    if array is None:
        array = _read_dxf_with_ezdxf(path)
    array = dedupe_points_2d(array)
    if len(array) < 3:
        raise ValueError("DXF con meno di 3 punti distinti e finiti")
    return array


SECTION_EXTENSIONS = ('.las', '.laz', '.csv', '.dxf')  # in ordine di preferenza (intensità prima)


def _section_geometry_meta_from_map(across, map_x, map_y):
    """Origine e normale della sezione dalle coordinate di mappa dei punti (CSV v22.1+)."""
    ok = np.isfinite(across) & np.isfinite(map_x) & np.isfinite(map_y)
    if ok.sum() < 2 or np.ptp(across[ok]) <= 0:
        return {}
    design = np.column_stack((np.ones(ok.sum()), across[ok]))
    (ox, nx), *_ = np.linalg.lstsq(design, map_x[ok], rcond=None)
    (oy, ny), *_ = np.linalg.lstsq(design, map_y[ok], rcond=None)
    norm = math.hypot(nx, ny)
    if norm <= 0:
        return {}
    return {'origine_x': float(ox), 'origine_y': float(oy), 'normale_x': float(nx / norm), 'normale_y': float(ny / norm)}


def is_section_csv(path):
    try:
        with open(path, 'r', encoding='utf-8', errors='replace') as stream:
            header = stream.readline()
    except OSError:
        return False
    return 'x_trasversale_m' in header and 'quota_m' in header


def read_section_file(path):
    """Legge una sezione DXF, LAS/LAZ o CSV: (punti Nx2 distinti, intensità o None, metadati)."""
    ext = os.path.splitext(str(path))[1].lower()
    if ext == '.dxf':
        return read_section_dxf(path), None, read_section_metadata(path)
    if ext in ('.las', '.laz'):
        with open_las(path) as reader:
            las = reader.read()
            meta = {}
            for vlr in reader.header.vlrs:
                if getattr(vlr, 'user_id', '') == LAS_META_USER_ID:
                    try:
                        meta = json.loads(bytes(vlr.record_data).decode('utf-8'))
                    except Exception:
                        meta = {}
        raw = np.column_stack((np.asarray(las.x, dtype=float), np.asarray(las.y, dtype=float)))
        intensity = np.asarray(las.intensity, dtype=float)
    elif ext == '.csv':
        df = _pd().read_csv(path, sep=';', decimal=',')
        if not {'x_trasversale_m', 'quota_m'}.issubset(df.columns):
            raise ValueError("CSV di sezione senza colonne x_trasversale_m e quota_m")
        raw = df[['x_trasversale_m', 'quota_m']].to_numpy(dtype=float)
        intensity = df['intensita'].to_numpy(dtype=float) if 'intensita' in df.columns else None
        meta = {}
        if {'x_mappa', 'y_mappa'}.issubset(df.columns):
            meta = _section_geometry_meta_from_map(raw[:, 0], df['x_mappa'].to_numpy(dtype=float),
                                                   df['y_mappa'].to_numpy(dtype=float))
    else:
        raise ValueError(f"Formato di sezione non supportato: {ext}")
    points, kept = dedupe_points_2d(raw, return_index=True)
    if len(points) < 3:
        raise ValueError("Sezione con meno di 3 punti distinti e finiti")
    return points, (intensity[kept] if intensity is not None else None), meta


_DXF_R12_HEADER = "0\nSECTION\n2\nHEADER\n9\n$ACADVER\n1\nAC1009\n0\nENDSEC\n"


DXF_META_MARKER = "ESTRATTORE_PROFILI_METADATI"


def _meta_text(value):
    """Valore di metadato su una riga ASCII (caratteri speciali codificati come %XX)."""
    if isinstance(value, (float, np.floating)):
        return repr(float(value)) if np.isfinite(value) else ""
    if isinstance(value, (np.integer,)):
        value = int(value)
    return quote(str(value), safe=" -_.,:;/()+[]'#&@!*$|")


def write_point_dxf(filepath, data, block_size=20000, metadata=None):
    """DXF ASCII R12 (AC1009) con entita POINT sul layer SEZIONE.
    R12 ammette questa struttura minima ed e letto da qualunque CAD.

    metadata: dati della sezione (profilo, progressiva, coordinate, CRS, ...) scritti come
    commenti DXF (codice 999) in testa al file: i CAD li ignorano, questo programma li usa
    per georeferenziare la sezione anche in sessioni successive."""
    comments = ""
    if metadata:
        lines = [f"999\n{DXF_META_MARKER}\n"]
        for key, value in metadata.items():
            text = _meta_text(value)
            if text != "":
                lines.append(f"999\n{key}={text}\n")
        comments = "".join(lines)
    header = comments + (
        _DXF_R12_HEADER +
        "0\nSECTION\n2\nTABLES\n0\nTABLE\n2\nLAYER\n70\n1\n"
        "0\nLAYER\n2\nSEZIONE\n70\n0\n62\n7\n6\nCONTINUOUS\n"
        "0\nENDTAB\n0\nENDSEC\n0\nSECTION\n2\nENTITIES\n"
    )
    record = "0\nPOINT\n8\nSEZIONE\n10\n%.6f\n20\n%.6f\n30\n0.000000\n"
    xy = np.asarray(data, dtype=float)[:, :2]
    with open(filepath, 'w', encoding='ascii', newline='\n', buffering=1 << 20) as stream:
        stream.write(header)
        for start in range(0, len(xy), block_size):
            block = xy[start:start + block_size]
            # Formattazione '%' in un'unica operazione per blocco.
            stream.write((record * len(block)) % tuple(block.ravel().tolist()))
        stream.write("0\nENDSEC\n0\nEOF\n")


def read_section_metadata(path, limit=16384):
    """Legge i metadati della sezione dai commenti 999 in testa al DXF (dizionario vuoto se assenti)."""
    try:
        with open(path, 'rb') as stream:
            head = stream.read(limit)
    except OSError:
        return {}
    lines = head.replace(b'\r', b'').split(b'\n')
    meta, inside = {}, False
    for code, value in zip(lines[0::2], lines[1::2]):
        if code.strip() != b'999':
            break  # i metadati stanno solo all'inizio del file
        text = value.decode('ascii', 'replace').strip()
        if text == DXF_META_MARKER:
            inside = True
        elif inside and '=' in text:
            key, raw = text.split('=', 1)
            meta[key.strip()] = unquote(raw.strip())
    return meta


def _meta_number(meta, key):
    try:
        value = float(meta[key])
    except (KeyError, TypeError, ValueError):
        return np.nan
    return value if math.isfinite(value) else np.nan


def section_geometry_from_metadata(meta):
    """Geometria della sezione dai metadati DXF, oppure None se mancano le coordinate."""
    if not meta:
        return None
    ox, oy = _meta_number(meta, 'origine_x'), _meta_number(meta, 'origine_y')
    if not (np.isfinite(ox) and np.isfinite(oy)):
        return None
    number = _meta_number(meta, 'profilo')
    geom = {'source': 'metadati DXF', 'profile_number': int(number) if np.isfinite(number) else None,
            'origin': (ox, oy, _meta_number(meta, 'origine_z')), 'chainage': _meta_number(meta, 'progressiva_m'),
            'azimuth_deg': _meta_number(meta, 'azimut_gradi'),
            'normal': (_meta_number(meta, 'normale_x'), _meta_number(meta, 'normale_y')),
            'start': (_meta_number(meta, 'inizio_x'), _meta_number(meta, 'inizio_y')),
            'end': (_meta_number(meta, 'fine_x'), _meta_number(meta, 'fine_y')),
            'crs': meta.get('crs', ''), 'width': _meta_number(meta, 'larghezza_sezione_m'),
            'thickness': _meta_number(meta, 'spessore_sezione_m'), 'points': _meta_number(meta, 'punti'),
            'date': meta.get('data', ''), 'route': {'nome_strada': meta.get('strada', ''),
                                                    'km_iniziale': meta.get('km_iniziale', ''),
                                                    'km_finale': meta.get('km_finale', '')}}
    _complete_geometry(geom)
    return geom


def _complete_geometry(geom):
    """Ricava normale/azimut dagli estremi della sezione (o viceversa) quando mancano."""
    normal = np.asarray(geom.get('normal', (np.nan, np.nan)), dtype=float)
    start = np.asarray(geom.get('start', (np.nan, np.nan)), dtype=float)
    end = np.asarray(geom.get('end', (np.nan, np.nan)), dtype=float)
    if not np.all(np.isfinite(normal)) and np.all(np.isfinite(start)) and np.all(np.isfinite(end)):
        span = end - start
        length = float(np.hypot(*span))
        if length > 0:
            normal = span / length
    if not np.all(np.isfinite(normal)) and np.isfinite(geom.get('azimuth_deg', np.nan)):
        a = math.radians(geom['azimuth_deg'])
        normal = np.array([-math.cos(a), math.sin(a)])  # tangente (sin a, cos a) ruotata di 90°
    if np.all(np.isfinite(normal)) and not np.isfinite(geom.get('azimuth_deg', np.nan)):
        tangent = np.array([normal[1], -normal[0]])
        geom['azimuth_deg'] = float(np.degrees(np.arctan2(tangent[0], tangent[1])) % 360.0)
    geom['normal'] = tuple(float(v) for v in normal)
    return geom


def section_geometry_from_profile(profile, number, crs_text=""):
    """Geometria della sezione da un profilo calcolato in questa sessione."""
    origin = np.asarray(profile['origin'], dtype=float)
    return {'source': 'sezioni in memoria', 'profile_number': int(number),
            'origin': (float(origin[0]), float(origin[1]), float(origin[2]) if len(origin) > 2 else np.nan),
            'chainage': float(profile.get('chainage', np.nan)), 'azimuth_deg': float(profile.get('azimuth_deg', np.nan)),
            'normal': tuple(float(v) for v in profile['normal_2d']),
            'start': tuple(float(v) for v in profile['start_point_2d']),
            'end': tuple(float(v) for v in profile['end_point_2d']), 'crs': crs_text}


def profile_number_from_filename(filename):
    """Numero di profilo dall'ultimo gruppo di cifre del nome (profilo_0023.dxf -> 23)."""
    stem = os.path.splitext(os.path.basename(str(filename)))[0]
    match = re.search(r"(\d+)(?!.*\d)", stem)
    return int(match.group(1)) if match else None


def read_coordinate_report(folder):
    """Legge il report coordinate dell'estrazione (formati v20-v22) presente nella cartella.
    Restituisce ({numero_profilo: geometria}, percorso). Senza estremi della sezione la
    direzione viene ricavata dalle origini delle sezioni adiacenti."""
    pd = _pd()
    try:
        candidates = [c for c in glob.glob(os.path.join(glob.escape(folder), "*report_coordinate*"))
                      if c.lower().endswith(('.txt', '.csv'))]
    except OSError:
        return {}, None
    candidates.sort(key=os.path.getmtime, reverse=True)
    for path in candidates:
        frame = None
        for sep, dec in ((';', ','), ('\t', ','), (',', '.')):
            try:
                df = pd.read_csv(path, sep=sep, decimal=dec)
            except Exception:
                continue
            if {'profilo', 'origine_x', 'origine_y'}.issubset(df.columns) and \
                    pd.api.types.is_numeric_dtype(df['origine_x']) and pd.api.types.is_numeric_dtype(df['origine_y']):
                frame = df
                break
        if frame is None or frame.empty:
            continue

        def column(name):
            if name in frame.columns and pd.api.types.is_numeric_dtype(frame[name]):
                return frame[name].to_numpy(dtype=float)
            return np.full(len(frame), np.nan)
        numbers = pd.to_numeric(frame['profilo'], errors='coerce').to_numpy()
        ox, oy, oz = column('origine_x'), column('origine_y'), column('origine_z')
        chain, azim = column('progressiva_m'), column('azimut_gradi')
        sx, sy, ex, ey = column('inizio_x'), column('inizio_y'), column('fine_x'), column('fine_y')
        crs_values = frame['crs'].astype(str).tolist() if 'crs' in frame.columns else [''] * len(frame)
        valid = np.flatnonzero(np.isfinite(numbers) & np.isfinite(ox) & np.isfinite(oy))
        order = valid[np.argsort(numbers[valid], kind='stable')]
        geoms = {}
        for position, row in enumerate(order):
            crs_text = crs_values[row] if crs_values[row].lower() not in ('nan', 'none') else ''
            geom = {'source': 'report coordinate', 'profile_number': int(numbers[row]),
                    'origin': (ox[row], oy[row], oz[row]), 'chainage': chain[row], 'azimuth_deg': azim[row],
                    'normal': (np.nan, np.nan), 'start': (sx[row], sy[row]), 'end': (ex[row], ey[row]),
                    'crs': crs_text}
            if not (np.isfinite(sx[row]) and np.isfinite(ex[row])) and not np.isfinite(azim[row]) and len(order) > 1:
                prev_row = order[max(position - 1, 0)]
                next_row = order[min(position + 1, len(order) - 1)]
                direction = np.array([ox[next_row] - ox[prev_row], oy[next_row] - oy[prev_row]])
                length = float(np.hypot(*direction))
                if length > 0:
                    tangent = direction / length
                    geom['normal'] = (-tangent[1], tangent[0])
            geoms[int(numbers[row])] = _complete_geometry(geom)
        if geoms:
            return geoms, path
    return {}, None


def apply_section_geometry(result, geom):
    """Copia nel risultato le coordinate della sezione e del punto critico."""
    origin = geom['origin']
    if geom.get('profile_number') is not None:
        result['profile_index'] = int(geom['profile_number']) - 1
    result['map_x'], result['map_y'], result['map_z'] = (float(origin[0]), float(origin[1]), float(origin[2]))
    result['chainage'] = float(geom.get('chainage', np.nan))
    result['azimuth_deg'] = float(geom.get('azimuth_deg', np.nan))
    start, end = geom.get('start', (np.nan, np.nan)), geom.get('end', (np.nan, np.nan))
    result['section_start_x'], result['section_start_y'] = float(start[0]), float(start[1])
    result['section_end_x'], result['section_end_y'] = float(end[0]), float(end[1])
    result['coord_source'] = geom.get('source', '')
    route = geom.get('route') or {}
    if any(str(v).strip() for v in route.values()):
        result['section_route'] = dict(route)
    if geom.get('crs'):
        result['crs_text'] = geom['crs']
    for key, target in (('width', 'section_width'), ('thickness', 'section_thickness'),
                        ('points', 'section_points'), ('date', 'extraction_date')):
        value = geom.get(key)
        if value is not None and value == value and value != '':
            result[target] = value
    normal = np.asarray(geom.get('normal', (np.nan, np.nan)), dtype=float)
    vehicle = result.get('vehicle')
    cx = float(vehicle[2]) if vehicle and np.isfinite(vehicle[2]) else np.nan
    if np.isfinite(cx) and np.all(np.isfinite(normal)):
        result['critical_map_x'] = float(origin[0] + normal[0] * cx)
        result['critical_map_y'] = float(origin[1] + normal[1] * cx)
    else:
        result.pop('critical_map_x', None)
        result.pop('critical_map_y', None)


def _dxf_safe_text(text):
    return re.sub(r'[\r\n]+', ' ', str(text)).encode('ascii', 'replace').decode('ascii')


def write_plan_dxf(filepath, axis_xyz, profiles, text_height=None, label_step=1):
    """Planimetria R12: asse (POLYLINE 3D), tracce delle sezioni (LINE) ed etichette (TEXT)
    in coordinate reali, da sovrapporre a cartografia o rilievi nel CAD."""
    axis_xyz = np.asarray(axis_xyz, dtype=float)
    if text_height is None:
        lengths = [float(np.hypot(*(np.asarray(p['end_point_2d']) - np.asarray(p['start_point_2d']))))
                   for p in profiles[:50]]
        text_height = max(0.25, (np.median(lengths) if lengths else 20.0) / 25.0)
    out = [_DXF_R12_HEADER,
           "0\nSECTION\n2\nTABLES\n",
           "0\nTABLE\n2\nLTYPE\n70\n1\n0\nLTYPE\n2\nCONTINUOUS\n70\n0\n3\nSolid line\n72\n65\n73\n0\n40\n0.0\n"
           "0\nENDTAB\n",
           "0\nTABLE\n2\nLAYER\n70\n3\n"]
    for name, color in (("ASSE", 1), ("SEZIONI", 5), ("ETICHETTE", 7)):
        out.append(f"0\nLAYER\n2\n{name}\n70\n0\n62\n{color}\n6\nCONTINUOUS\n")
    out.append("0\nENDTAB\n")
    out.append("0\nTABLE\n2\nSTYLE\n70\n1\n0\nSTYLE\n2\nSTANDARD\n70\n0\n40\n0.0\n41\n1.0\n50\n0.0\n"
               "71\n0\n42\n2.5\n3\ntxt\n4\n\n0\nENDTAB\n0\nENDSEC\n")
    out.append("0\nSECTION\n2\nENTITIES\n")
    if len(axis_xyz) >= 2:
        out.append("0\nPOLYLINE\n8\nASSE\n66\n1\n10\n0.0\n20\n0.0\n30\n0.0\n70\n8\n")
        for x, y, z in axis_xyz[:, :3]:
            out.append("0\nVERTEX\n8\nASSE\n10\n%.4f\n20\n%.4f\n30\n%.4f\n70\n32\n" % (x, y, z))
        out.append("0\nSEQEND\n8\nASSE\n")
    for i, profile in enumerate(profiles):
        (x1, y1), (x2, y2) = profile['start_point_2d'], profile['end_point_2d']
        z = float(profile['origin'][2]) if len(profile['origin']) > 2 else 0.0
        out.append("0\nLINE\n8\nSEZIONI\n10\n%.4f\n20\n%.4f\n30\n%.4f\n11\n%.4f\n21\n%.4f\n31\n%.4f\n"
                   % (x1, y1, z, x2, y2, z))
        if label_step and i % label_step == 0:
            angle = math.degrees(math.atan2(y2 - y1, x2 - x1))
            label = _dxf_safe_text(f"{i + 1}")
            out.append("0\nTEXT\n8\nETICHETTE\n10\n%.4f\n20\n%.4f\n30\n%.4f\n40\n%.3f\n1\n%s\n50\n%.3f\n"
                       % (x2, y2, z, text_height, label, angle))
    out.append("0\nENDSEC\n0\nEOF\n")
    with open(filepath, 'w', encoding='ascii', newline='\n') as stream:
        stream.write("".join(out))


# --- 2.2 I/O LAS/LAZ -----------------------------------------------------------
def _detect_laz_backend():
    try:
        available = laspy.LazBackend.detect_available()
    except Exception:
        return None
    for name in ("LazrsParallel", "Lazrs", "Laszip"):
        backend = getattr(laspy.LazBackend, name, None)
        if backend is not None and backend in available:
            return backend
    return None


LAZ_BACKEND = _detect_laz_backend()


def laz_backend_label():
    if LAZ_BACKEND is None:
        return "non disponibile (per i LAZ: pip install lazrs)"
    return {"LazrsParallel": "lazrs multi-thread", "Lazrs": "lazrs",
            "Laszip": "laszip"}.get(LAZ_BACKEND.name, str(LAZ_BACKEND.name))


def _fields_selection():
    try:
        sel = laspy.DecompressionSelection
        return sel.XY_RETURNS_CHANNEL | sel.Z | sel.INTENSITY | sel.CLASSIFICATION
    except Exception:
        return None


def open_las(path, fields_only=False):
    """Apre un LAS/LAZ con il backend LAZ piu veloce disponibile (lazrs multi-thread).
    fields_only=True decomprime solo XYZ, intensita e classe (LAZ 1.4, formati 6-10)."""
    kwargs = {}
    if str(path).lower().endswith('.laz'):
        if LAZ_BACKEND is None:
            raise RuntimeError("Per leggere i file LAZ installare il decompressore: pip install lazrs")
        kwargs['laz_backend'] = LAZ_BACKEND
        if fields_only:
            selection = _fields_selection()
            if selection is not None:
                kwargs['decompression_selection'] = selection
    try:
        return laspy.open(path, **kwargs)
    except TypeError:  # versioni di laspy senza decompression_selection
        kwargs.pop('decompression_selection', None)
        return laspy.open(path, **kwargs)


def _class_keep_mask(record, excluded):
    if not excluded:
        return None
    try:
        classes = np.asarray(record.classification)
    except Exception:
        return None
    keep = ~np.isin(classes, np.fromiter(excluded, dtype=np.int64))
    return None if keep.all() else keep


def _transform_xyz_arrays(transformer, x, y, z):
    if transformer is None:
        return np.asarray(x), np.asarray(y), np.asarray(z)
    tx, ty, tz = transformer.transform(x, y, z)
    return np.asarray(tx), np.asarray(ty), np.asarray(tz)


def load_point_cloud_ram(filepaths, transformers=None, excluded=frozenset(), chunk_size=1_000_000,
                         progress=None, cancel=None):
    """Carica le nuvole in un array Nx4 (x, y, z, intensita) preallocato, a blocchi."""
    transformers = transformers or {}
    counts = []
    for fp in filepaths:
        with open_las(fp) as reader:
            counts.append(int(reader.header.point_count))
    total = max(1, sum(counts))
    cloud = np.empty((sum(counts), 4), dtype=np.float64)
    offset = 0
    read = 0
    for fp in filepaths:
        with open_las(fp, fields_only=True) as reader:
            for chunk in reader.chunk_iterator(chunk_size):
                _check_cancel(cancel)
                keep = _class_keep_mask(chunk, excluded)
                x, y, z = np.asarray(chunk.x), np.asarray(chunk.y), np.asarray(chunk.z)
                intensity = np.asarray(chunk.intensity)
                read += len(x)
                if keep is not None:
                    x, y, z, intensity = x[keep], y[keep], z[keep], intensity[keep]
                x, y, z = _transform_xyz_arrays(transformers.get(fp), x, y, z)
                n = len(x)
                block = cloud[offset:offset + n]
                block[:, 0] = x
                block[:, 1] = y
                block[:, 2] = z
                block[:, 3] = intensity
                offset += n
                if progress:
                    progress(read / total)
    if offset < 0.8 * len(cloud):
        return cloud[:offset].copy()  # libera la memoria dei punti esclusi
    return cloud[:offset]


def sample_overview(point_cloud=None, files=None, transformers=None, excluded=frozenset(),
                    max_points=50000, chunk_size=1_000_000, cancel=None):
    """Campione Nx4 (x, y, z, intensita) per mappa, asse automatico e scala intensita."""
    if point_cloud is not None:
        if len(point_cloud) > max_points:
            return point_cloud[::len(point_cloud) // max_points, :4]
        return point_cloud[:, :4]
    if not files:
        return np.empty((0, 4))
    transformers = transformers or {}
    totals = []
    for info in files:
        with open_las(info['path']) as reader:
            totals.append(int(reader.header.point_count))
    total = sum(totals)
    if total == 0:
        return np.empty((0, 4))
    ratio = max_points / total
    parts = []
    for info, n_file in zip(files, totals):
        if n_file == 0:
            continue
        to_sample = max(1, int(n_file * ratio))
        step = max(1, n_file // to_sample)
        with open_las(info['path'], fields_only=True) as reader:
            for chunk in reader.chunk_iterator(chunk_size):
                _check_cancel(cancel)
                sampled = chunk[::step]
                if len(sampled) == 0:
                    continue
                keep = _class_keep_mask(sampled, excluded)
                x, y, z = np.asarray(sampled.x), np.asarray(sampled.y), np.asarray(sampled.z)
                intensity = np.asarray(sampled.intensity, dtype=float)
                if keep is not None:
                    x, y, z, intensity = x[keep], y[keep], z[keep], intensity[keep]
                x, y, z = _transform_xyz_arrays(transformers.get(info['path']), x, y, z)
                parts.append(np.column_stack((x, y, z, intensity)))
    return np.concatenate(parts, axis=0) if parts else np.empty((0, 4))


def robust_intensity_range(values):
    """Intervallo 2-98 percentile: contrasto stabile anche con pochi valori estremi."""
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return 0.0, 100.0
    low, high = np.percentile(values, [2.0, 98.0])
    if high <= low:
        high = low + 1.0
    return float(low), float(high)


LAS_META_USER_ID = "ESTRATTORE_PROF"


def write_profile_las(filepath, data, metadata=None):
    """Sezione LAS: X = ascissa trasversale, Y = quota, intensità originale. I metadati della
    sezione (georeferenziazione) sono salvati in un VLR."""
    header = laspy.LasHeader(point_format=3, version='1.2')
    if metadata:
        payload = json.dumps({k: (float(v) if isinstance(v, (np.floating,)) else (int(v) if isinstance(v, np.integer) else v))
                              for k, v in metadata.items()}, ensure_ascii=False).encode('utf-8')
        header.vlrs.append(laspy.VLR(user_id=LAS_META_USER_ID, record_id=1, description="metadati sezione",
                                     record_data=payload))
    header.scales = np.array([0.001, 0.001, 0.001])  # millimetro
    header.offsets = np.array([0.0, float(np.floor(np.min(data[:, 1]))), 0.0])
    las = laspy.LasData(header)
    las.x = data[:, 0]
    las.y = data[:, 1]
    las.z = np.zeros(len(data))
    las.intensity = np.clip(data[:, 2], 0, 65535).astype(np.uint16)
    las.write(filepath)


def write_profile_csv(filepath, data, profile=None):
    """CSV del profilo: ascissa trasversale, quota, intensita e, se nota la sezione, le
    coordinate di mappa di ogni punto proiettato sulla traccia della sezione."""
    frame = _pd().DataFrame(data[:, :3], columns=['x_trasversale_m', 'quota_m', 'intensita'])
    if profile is not None:
        origin, normal = profile['origin'], profile['normal_2d']
        frame['x_mappa'] = origin[0] + normal[0] * data[:, 0]
        frame['y_mappa'] = origin[1] + normal[1] * data[:, 0]
    frame.to_csv(filepath, index=False, sep=';', decimal=',')


# --- 2.3 Geometria delle sezioni --------------------------------------------------
def find_coord_columns(columns):
    """Riconosce le colonne X/Y/Z: prima per nome esatto, poi per parola iniziale."""
    roles = (('x', 'east', 'easting', 'est', 'e'),
             ('y', 'north', 'northing', 'nord', 'n'),
             ('z', 'h', 'height', 'elevation', 'alt', 'altitude', 'quota', 'elev', 'ellipsoidal_height'))

    def tokens(name):
        return [t for t in re.split(r'[^a-z0-9]+', str(name).strip().lower()) if t]

    chosen = []
    for keys in roles:
        found = None
        for strict in (True, False):
            for col in columns:
                if col in chosen:
                    continue
                toks = tokens(col)
                if not toks:
                    continue
                if ('_'.join(toks) in keys) if strict else (toks[0] in keys):
                    found = col
                    break
            if found is not None:
                break
        if found is not None:
            chosen.append(found)
    return chosen


def read_trajectory_csv(filepath):
    """Legge una traiettoria CSV (';' o ','; virgola o punto decimale). Restituisce (dati Nx3, df)."""
    pd = _pd()
    df = pd.read_csv(filepath, delimiter=';')
    if df.shape[1] == 1:
        df = pd.read_csv(filepath, delimiter=',')
    coord_cols = find_coord_columns(df.columns)
    if len(coord_cols) != 3:
        raise ValueError(f"Impossibile trovare le 3 colonne di coordinate (X,Y,Z). Trovate: {coord_cols}")
    coords = df[coord_cols].apply(
        lambda s: pd.to_numeric(s.astype(str).str.strip().str.replace(',', '.', regex=False), errors='coerce')
        if not pd.api.types.is_numeric_dtype(s) else s)
    data = coords.to_numpy(dtype=float)
    data = data[np.isfinite(data).all(axis=1)]
    if len(data) < 2:
        raise ValueError("La traiettoria contiene meno di 2 punti numerici validi.")
    return data, df, coord_cols


def compute_profile_positions(trajectory, interval, width):
    """Sezioni a passo costante lungo la progressiva PLANIMETRICA, con tangente
    orizzontale unitaria; la quota dell'origine e interpolata sulla traiettoria."""
    if trajectory is None or interval <= 0:
        return []
    points = np.asarray(trajectory, dtype=float)
    if len(points) < 2:
        return []
    lengths_all = np.linalg.norm(np.diff(points[:, :2], axis=0), axis=1)
    keep = np.concatenate(([True], lengths_all > 1e-9))  # vertici duplicati in planimetria
    points = points[keep]
    if len(points) < 2:
        return []
    vectors = np.diff(points, axis=0)
    lengths = np.linalg.norm(vectors[:, :2], axis=1)
    cumulative = np.concatenate(([0.0], np.cumsum(lengths)))
    distances = np.arange(interval, cumulative[-1] + 1e-12, interval)
    if distances.size == 0:
        return []
    indices = np.searchsorted(cumulative, distances, side='left') - 1
    indices = np.clip(indices, 0, len(lengths) - 1)
    fractions = (distances - cumulative[indices]) / lengths[indices]
    origins = points[indices] + vectors[indices] * fractions[:, None]
    tangents_2d = vectors[indices, :2] / lengths[indices, None]
    tangents = np.column_stack((tangents_2d, np.zeros(len(tangents_2d))))
    normals = np.column_stack((-tangents_2d[:, 1], tangents_2d[:, 0]))
    starts = origins[:, :2] - normals * (width / 2.0)
    ends = origins[:, :2] + normals * (width / 2.0)
    azimuths = np.degrees(np.arctan2(tangents_2d[:, 0], tangents_2d[:, 1])) % 360.0
    return [{'origin': origins[i], 'tangent': tangents[i], 'normal_2d': normals[i],
             'start_point_2d': starts[i], 'end_point_2d': ends[i],
             'chainage': float(distances[i]), 'azimuth_deg': float(azimuths[i])}
            for i in range(len(origins))]


def strip_to_profile(points, profile, width, thickness):
    """Seleziona i punti nella striscia della sezione e li porta in coordinate di sezione
    (ascissa trasversale, quota, intensita) in un unico passaggio."""
    if len(points) == 0:
        return EMPTY_PROFILE
    origin, tangent = profile['origin'], profile['tangent']
    dx = points[:, 0] - origin[0]
    dy = points[:, 1] - origin[1]
    along = dx * tangent[0] + dy * tangent[1]
    across = -dx * tangent[1] + dy * tangent[0]
    mask = (np.abs(along) < thickness / 2.0) & (np.abs(across) < width / 2.0)
    if not mask.any():
        return EMPTY_PROFILE
    return np.column_stack((across[mask], points[mask, 2], points[mask, 3]))


def strip_query_centers(profile, width, thickness):
    """Centri e raggio di piccoli cerchi che coprono esattamente la striscia della sezione
    (area interrogata ~1,6 volte la striscia, contro ~30 volte di un unico cerchio)."""
    spacing = max(float(thickness), float(width) / 512.0)
    count = max(1, int(np.ceil(width / spacing)))
    offsets = -width / 2.0 + spacing / 2.0 + spacing * np.arange(count)
    centers = np.asarray(profile['origin'][:2], dtype=float) + \
        offsets[:, None] * np.asarray(profile['normal_2d'], dtype=float)[None, :]
    radius = float(np.hypot(spacing / 2.0, thickness / 2.0)) * (1.0 + 1e-9)
    return centers, radius


def extract_profiles_ram(point_cloud, kdtree, profiles, indices, width, thickness):
    """Estrazione in RAM: un'unica interrogazione KD-tree multi-thread per il lotto."""
    indices = [int(i) for i in indices]
    if not indices:
        return {}
    centers, counts, radius = [], [], None
    for idx in indices:
        c, radius = strip_query_centers(profiles[idx], width, thickness)
        centers.append(c)
        counts.append(len(c))
    lists = kdtree.query_ball_point(np.vstack(centers), r=radius, workers=-1, return_sorted=False)
    out = {}
    position = 0
    for idx, k in zip(indices, counts):
        group = lists[position:position + k]
        position += k
        size = sum(len(g) for g in group)
        if size == 0:
            out[idx] = EMPTY_PROFILE
            continue
        flat = np.fromiter((i for g in group for i in g), dtype=np.intp, count=size)
        candidates = np.unique(flat)
        out[idx] = strip_to_profile(point_cloud[candidates], profiles[idx], width, thickness)
    return out


def _local_frames(transformer, origins, tangents, length=1.0):
    """Mappa affine locale CRS sorgente -> (lungo, trasversale) di ogni sezione.

    Con riproiezione si trasformano solo i punti vicini alle sezioni: le coordinate
    sorgente passano per un prefiltro affine con margine, poi per la trasformazione
    esatta e il filtro definitivo (risultato identico, molto meno lavoro per pyproj)."""
    normals = np.column_stack((-tangents[:, 1], tangents[:, 0]))
    n = len(origins)
    if transformer is None:
        source_origins = origins.copy()
        k_mat = np.empty((n, 2, 2))
        k_mat[:, :, 0] = tangents
        k_mat[:, :, 1] = normals
    else:
        pts = np.vstack((origins, origins + tangents * length, origins + normals * length))
        sx, sy = transformer.transform(pts[:, 0], pts[:, 1], direction='INVERSE')
        sx, sy = np.asarray(sx, dtype=float), np.asarray(sy, dtype=float)
        s0 = np.column_stack((sx[:n], sy[:n]))
        s1 = np.column_stack((sx[n:2 * n], sy[n:2 * n]))
        s2 = np.column_stack((sx[2 * n:], sy[2 * n:]))
        source_origins = s0
        k_mat = np.stack(((s1 - s0) / length, (s2 - s0) / length), axis=2)
    a_mat = np.linalg.inv(k_mat)
    return source_origins, k_mat, a_mat


def extract_profiles_low_ram(files, profiles, indices, width, thickness, sink,
                             transformers=None, excluded=frozenset(), chunk_size=1_000_000,
                             progress=None, cancel=None):
    """Low RAM: legge ogni LAS/LAZ UNA sola volta e passa a sink(indice, dati Nx3)
    i punti di ogni sezione in coordinate di sezione, blocco per blocco."""
    indices = [int(i) for i in indices]
    if not indices:
        return
    transformers = transformers or {}
    radius = float(np.hypot(width / 2.0, thickness / 2.0))
    half_t, half_w = thickness / 2.0, width / 2.0
    origins = np.asarray([profiles[i]['origin'][:2] for i in indices], dtype=float)
    tangents = np.asarray([profiles[i]['tangent'][:2] for i in indices], dtype=float)
    boxes = np.column_stack((origins - radius, origins + radius))

    plan, total_points = [], 0
    for info in files:
        fb = info['bbox']
        mask = ~((boxes[:, 2] < fb[0]) | (boxes[:, 0] > fb[2]) |
                 (boxes[:, 3] < fb[1]) | (boxes[:, 1] > fb[3]))
        positions = np.flatnonzero(mask)
        if positions.size:
            with open_las(info['path']) as reader:
                count = int(reader.header.point_count)
            plan.append((info, positions))
            total_points += count
    total_points = max(1, total_points)
    processed = 0

    for info, positions in plan:
        path = info['path']
        transformer = transformers.get(path)
        full_transform = None  # trasformazione dell'intero blocco (se l'inversa non e disponibile)
        try:
            src_origins, k_mat, a_mat = _local_frames(transformer, origins[positions], tangents[positions])
        except Exception as exc:
            LOGGER.warning("Prefiltro nel CRS sorgente non disponibile (%s): trasformazione completa", exc)
            full_transform, transformer = transformer, None
            src_origins, k_mat, a_mat = _local_frames(None, origins[positions], tangents[positions])
        if transformer is None:
            margin = 1e-9
        else:
            margin = 0.05 + 1e-3 * width  # metri: ampiamente oltre l'errore di linearizzazione
        reach = radius + margin
        half_extent = reach * np.sqrt((k_mat ** 2).sum(axis=2))  # semiassi in unita sorgente
        src_boxes = np.column_stack((src_origins - half_extent, src_origins + half_extent))
        tree = cKDTree(src_origins)
        max_extent = float(np.max(half_extent)) if len(half_extent) else 0.0
        with open_las(path, fields_only=True) as reader:
            for chunk in reader.chunk_iterator(chunk_size):
                _check_cancel(cancel)
                if full_transform is not None:
                    x, y, z_full = _transform_xyz_arrays(full_transform, chunk.x, chunk.y, chunk.z)
                else:
                    x = np.asarray(chunk.x)
                    y = np.asarray(chunk.y)
                    z_full = None
                n_chunk = len(x)
                processed += n_chunk
                if n_chunk == 0:
                    continue
                bbox = (float(x.min()), float(y.min()), float(x.max()), float(y.max()))
                center = ((bbox[0] + bbox[2]) * 0.5, (bbox[1] + bbox[3]) * 0.5)
                chunk_radius = 0.5 * math.hypot(bbox[2] - bbox[0], bbox[3] - bbox[1]) + max_extent * 1.5
                nearby = np.asarray(tree.query_ball_point(center, r=chunk_radius), dtype=np.intp)
                if nearby.size:
                    hit = ~((src_boxes[nearby, 2] < bbox[0]) | (src_boxes[nearby, 0] > bbox[2]) |
                            (src_boxes[nearby, 3] < bbox[1]) | (src_boxes[nearby, 1] > bbox[3]))
                    nearby = nearby[hit]
                if nearby.size == 0:
                    if progress:
                        progress(processed / total_points)
                    continue
                union = (float(src_boxes[nearby, 0].min()), float(src_boxes[nearby, 1].min()),
                         float(src_boxes[nearby, 2].max()), float(src_boxes[nearby, 3].max()))
                union_mask = (x >= union[0]) & (x <= union[2]) & (y >= union[1]) & (y <= union[3])
                keep = _class_keep_mask(chunk, excluded)
                if keep is not None:
                    union_mask &= keep
                if not union_mask.any():
                    if progress:
                        progress(processed / total_points)
                    continue
                ux, uy = x[union_mask], y[union_mask]
                uz = (z_full if z_full is not None else np.asarray(chunk.z))[union_mask]
                ui = np.asarray(chunk.intensity)[union_mask]
                for local in nearby:
                    so, a = src_origins[local], a_mat[local]
                    dxs = ux - so[0]
                    dys = uy - so[1]
                    along = a[0, 0] * dxs + a[0, 1] * dys
                    across = a[1, 0] * dxs + a[1, 1] * dys
                    pre = (np.abs(along) < half_t + margin) & (np.abs(across) < half_w + margin)
                    if not pre.any():
                        continue
                    if transformer is None:
                        candidates = np.column_stack((ux[pre], uy[pre], uz[pre], ui[pre]))
                    else:
                        tx, ty, tz = transformer.transform(ux[pre], uy[pre], uz[pre])
                        candidates = np.column_stack((tx, ty, tz, ui[pre]))
                    idx = indices[int(positions[local])]
                    data = strip_to_profile(candidates, profiles[idx], width, thickness)
                    if len(data):
                        sink(idx, data)
                if progress:
                    progress(processed / total_points)


class SpoolSink:
    """Accumula i punti dei profili in file binari temporanei (float64 Nx3), con un numero
    limitato di file aperti: la RAM resta costante anche con migliaia di sezioni."""

    def __init__(self, temp_dir, max_open=64):
        self.temp_dir = temp_dir
        self.max_open = max_open
        self.handles = OrderedDict()
        self.counts = {}

    def path(self, idx):
        return os.path.join(self.temp_dir, f"profile_{idx:08d}.bin")

    def __call__(self, idx, data):
        handle = self.handles.pop(idx, None)
        if handle is None:
            if len(self.handles) >= self.max_open:
                _, old = self.handles.popitem(last=False)
                old.close()
            handle = open(self.path(idx), 'ab', buffering=1 << 20)
        self.handles[idx] = handle
        np.ascontiguousarray(data, dtype=np.float64).tofile(handle)
        self.counts[idx] = self.counts.get(idx, 0) + len(data)

    def close(self):
        for handle in self.handles.values():
            handle.close()
        self.handles.clear()

    def read(self, idx):
        if not self.counts.get(idx):
            return EMPTY_PROFILE
        data = np.fromfile(self.path(idx), dtype=np.float64)
        if data.size % 3 != 0:
            raise ValueError(f"Spool temporaneo non valido per il profilo {idx + 1}")
        return data.reshape((-1, 3))


# --- 2.4 Rendering immagini (eseguibile in processi separati) ------------------------
def render_profile_image(path, data, options, width, title=None):
    """Disegna e salva l'immagine di un profilo (Figure senza pyplot: thread/process safe)."""
    fig = Figure(figsize=(12, 8))
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(111)
    bg = options.get('bg_color', 'white')
    transparent = bg == 'transparent'
    if transparent and str(options.get('image_format', '')).lower() in ('.jpg', '.jpeg'):
        transparent, bg = False, 'white'  # il JPEG non supporta la trasparenza
    if not transparent:
        fig.patch.set_facecolor(bg)
        ax.set_facecolor(bg)
    text_color = 'white' if bg == 'black' else 'black'
    if options.get('use_color'):
        vmin, vmax = options.get('intensity_limits', (None, None))
        ax.scatter(data[:, 0], data[:, 1], s=options['point_size'], c=data[:, 2],
                   cmap=options['colormap'], vmin=vmin, vmax=vmax, edgecolors='none')
    else:
        ax.scatter(data[:, 0], data[:, 1], s=options['point_size'], c=options['point_color'],
                   edgecolors='none')
    ax.set_xlim(-width / 2, width / 2)
    ax.set_aspect('equal')
    if options.get('show_axes'):
        ax.grid(True, alpha=0.3)
        ax.set_xlabel("Distanza dall'asse [m]", color=text_color)
        ax.set_ylabel("Quota [m]", color=text_color)
        ax.tick_params(colors=text_color)
        ax.axvline(0.0, color='red', lw=0.8, ls='--')
    else:
        ax.axis('off')
    if title:
        ax.set_title(title, color=text_color)
    fig.savefig(path, dpi=options['dpi'], bbox_inches='tight', transparent=transparent,
                facecolor=fig.get_facecolor())
    return path


class ProfileWriter:
    """Scrive i profili nel formato scelto. Le immagini (il passo piu lento) vengono
    generate in parallelo da un pool di processi, con ripiego automatico in caso di
    problemi del pool (ambienti senza multiprocessing, eseguibili congelati, ...)."""

    def __init__(self, output_dir, options, width, profiles, total, cancel=None, workers=None):
        self.output_dir = output_dir
        self.options = options
        self.width = width
        self.profiles = profiles
        self.cancel = cancel
        self.written = 0
        self._pending = {}
        self._pool = None
        self._workers = workers or default_workers(6)
        if (options['export_type'] == 'Immagine' and options.get('parallel', True)
                and total >= 20 and self._workers > 1):  # sotto ~20 immagini l'avvio dei processi non conviene
            try:
                self._pool = ProcessPoolExecutor(max_workers=self._workers,
                                                 mp_context=multiprocessing.get_context('spawn'))
            except Exception as exc:  # pragma: no cover - dipende dalla piattaforma
                LOGGER.warning("Pool di processi non disponibile: %s", exc)
                self._pool = None
        self.mode = f"{self._workers} processi" if self._pool else "sequenziale"

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        if exc_type is None:
            self.close()
        else:
            self._shutdown(cancel=True)
        return False

    def _title(self, idx, count):
        if not self.options.get('title'):
            return None
        profile = self.profiles[idx]
        parts = [f"Profilo {idx + 1:04d}", f"progressiva {profile.get('chainage', float('nan')):.2f} m",
                 f"{count} punti"]
        if self.options.get('route_reference'):
            parts.insert(0, self.options['route_reference'])
        return "  ·  ".join(parts)

    def _dxf_metadata(self, idx, count):
        profile = self.profiles[idx]
        origin, normal = profile['origin'], profile['normal_2d']
        start, end = profile['start_point_2d'], profile['end_point_2d']
        route = self.options.get('route_fields', {})
        return OrderedDict([
            ('software', f"{APP_NAME} v{APP_VERSION}"),
            ('data', self.options.get('timestamp') or time.strftime('%Y-%m-%d %H:%M:%S')),
            ('profilo', idx + 1), ('progressiva_m', float(profile.get('chainage', np.nan))),
            ('origine_x', float(origin[0])), ('origine_y', float(origin[1])),
            ('origine_z', float(origin[2]) if len(origin) > 2 else np.nan),
            ('azimut_gradi', float(profile.get('azimuth_deg', np.nan))),
            ('normale_x', float(normal[0])), ('normale_y', float(normal[1])),
            ('inizio_x', float(start[0])), ('inizio_y', float(start[1])),
            ('fine_x', float(end[0])), ('fine_y', float(end[1])),
            ('larghezza_sezione_m', float(self.width)),
            ('spessore_sezione_m', float(self.options.get('thickness', np.nan))),
            ('punti', int(count)), ('crs', self.options.get('crs_label', '')),
            ('strada', route.get('nome_strada', '')), ('km_iniziale', route.get('km_iniziale', '')),
            ('km_finale', route.get('km_finale', ''))])

    def write(self, idx, data):
        if data is None or len(data) == 0:
            return
        export_type = self.options['export_type']
        base = os.path.join(self.output_dir, f"profilo_{idx + 1:04d}")
        if self.options.get('also_las') and export_type != 'Dati Geometrici (LAS)':
            write_profile_las(base + '.las', data, metadata=self._dxf_metadata(idx, len(data)))
        if export_type == 'Dati Geometrici (DXF)':
            write_point_dxf(base + '.dxf', data, metadata=self._dxf_metadata(idx, len(data)))
        elif export_type == 'Dati Geometrici (CSV)':
            write_profile_csv(base + '.csv', data, self.profiles[idx])
        elif export_type == 'Dati Geometrici (LAS)':
            write_profile_las(base + '.las', data, metadata=self._dxf_metadata(idx, len(data)))
        elif export_type == 'Immagine':
            args = (base + self.options['image_format'], np.ascontiguousarray(data), self.options,
                    self.width, self._title(idx, len(data)))
            if self._pool is not None:
                self._throttle()
            if self._pool is not None:
                try:
                    future = self._pool.submit(render_profile_image, *args)
                    self._pending[future] = args
                    return
                except Exception as exc:
                    LOGGER.warning("Invio al pool non riuscito, ripiego sequenziale: %s", exc)
                    for leftover in self._abandon_pool():
                        render_profile_image(*leftover)
                        self.written += 1
            render_profile_image(*args)
        else:
            raise ValueError(f"Tipo di esportazione sconosciuto: {export_type}")
        self.written += 1

    def _throttle(self):
        while self._pool is not None and len(self._pending) >= self._workers * 2:
            done, _ = wait(list(self._pending), return_when=FIRST_COMPLETED)
            self._collect(done)
            _check_cancel(self.cancel)

    def _collect(self, done):
        retry = []
        for future in done:
            args = self._pending.pop(future)
            try:
                future.result()
                self.written += 1
            except BrokenProcessPool:
                retry.append(args)
        if retry:
            retry.extend(self._abandon_pool())
            for args in retry:
                render_profile_image(*args)
                self.written += 1

    def _abandon_pool(self):
        """Chiude un pool guasto e restituisce i lavori ancora da eseguire."""
        LOGGER.warning("Pool di processi interrotto: completamento in modalita sequenziale")
        pool, self._pool = self._pool, None
        leftovers = []
        for future, args in list(self._pending.items()):
            try:
                future.result(timeout=30)
                self.written += 1
            except Exception:
                leftovers.append(args)
        self._pending.clear()
        if pool is not None:
            _shutdown_executor(pool, wait=False, cancel=True)
        self.mode = "sequenziale (ripiego)"
        return leftovers

    def close(self):
        try:
            while self._pending:
                _check_cancel(self.cancel)
                done, _ = wait(list(self._pending), timeout=0.5, return_when=FIRST_COMPLETED)
                self._collect(done)
        finally:
            self._shutdown(cancel=self.cancel is not None and self.cancel.is_set())

    def _shutdown(self, cancel=False):
        if self._pool is not None:
            _shutdown_executor(self._pool, wait=not cancel, cancel=cancel)
            self._pool = None
        self._pending.clear()


# --- 2.5 Motore altezze libere --------------------------------------------------------
def fit_road_ransac(x, z, tolerance, trials=500):
    """RANSAC lineare deterministico (seme 42) sul profilo di superficie stradale."""
    if len(x) < 3:
        raise ValueError("Candidati stradali insufficienti")
    x = np.asarray(x, dtype=float)
    z = np.asarray(z, dtype=float)
    trials = min(trials, 250 if len(x) >= 5000 else 500)
    rng = np.random.default_rng(42)
    first = rng.integers(0, len(x), trials)
    second = (first + rng.integers(1, len(x), trials)) % len(x)
    pairs = np.column_stack((first, second)).astype(np.intp)
    dx = x[pairs[:, 1]] - x[pairs[:, 0]]
    valid = np.abs(dx) >= 1e-12
    if not np.any(valid):
        raise ValueError("RANSAC non convergente")
    pairs = pairs[valid]
    dx = dx[valid]
    slopes = (z[pairs[:, 1]] - z[pairs[:, 0]]) / dx
    intercepts = z[pairs[:, 0]] - slopes * x[pairs[:, 0]]
    best_count, best_mean, best_mask = -1, np.inf, None
    block = 128
    for row in range(0, len(slopes), block):
        a = slopes[row:row + block, None]
        b = intercepts[row:row + block, None]
        residuals = np.abs(z[None, :] - (a * x[None, :] + b))
        masks = residuals <= tolerance
        counts = masks.sum(axis=1)
        sums = np.where(masks, residuals, 0.0).sum(axis=1)
        means = np.divide(sums, counts, out=np.full(len(counts), np.inf), where=counts > 0)
        order = np.lexsort((means, -counts))  # massimo numero di inlier, poi residuo minimo
        k = int(order[0])
        if counts[k] > best_count or (counts[k] == best_count and means[k] < best_mean):
            best_count, best_mean, best_mask = int(counts[k]), float(means[k]), masks[k].copy()
    if best_mask is None or best_mask.sum() < 2:
        raise ValueError("RANSAC non convergente")
    a, b = np.polyfit(x[best_mask], z[best_mask], 1)
    rmse = float(np.sqrt(np.mean((z[best_mask] - (a * x[best_mask] + b)) ** 2)))
    return float(a), float(b), rmse


def build_surface_bins(x, z, p):
    """Quota di superficie per cella trasversale (percentile), adattivo alla densita."""
    edges = np.arange(p["xmin"], p["xmax"] + p["cell"], p["cell"])
    centers = (edges[:-1] + edges[1:]) * 0.5
    surface = np.full(len(centers), np.nan, dtype=float)
    counts = np.zeros(len(centers), dtype=np.int32)
    if len(x) < 50000:
        for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
            mask = (x >= lo) & (x < hi)
            count = int(np.count_nonzero(mask))
            counts[i] = count
            if count:
                surface[i] = float(np.percentile(z[mask], p["percentile"]))
        return centers, surface, counts
    ids = np.floor((x - p["xmin"]) / p["cell"]).astype(np.int32)
    valid = (ids >= 0) & (ids < len(centers))
    if not np.any(valid):
        return centers, surface, counts
    ids_valid, z_valid = ids[valid], z[valid]
    order = np.argsort(ids_valid, kind='stable')
    ids_sorted, z_sorted = ids_valid[order], z_valid[order]
    unique, starts, nums = np.unique(ids_sorted, return_index=True, return_counts=True)
    counts[unique] = nums
    for cell_id, first, num in zip(unique, starts, nums):
        surface[cell_id] = float(np.percentile(z_sorted[first:first + num], p["percentile"]))
    return centers, surface, counts


def bridge_surface_gaps(centers, surface, counts, p):
    """Ricostruisce soltanto lacune interne, delimitate da bitume valido sui due lati."""
    if not p.get("bridge_gaps", True):
        return surface.copy(), np.zeros(len(surface), dtype=bool)
    out = surface.copy()
    bridged = np.zeros(len(surface), dtype=bool)
    valid = np.isfinite(surface) & (counts > 0)
    valid_ids = np.where(valid)[0]
    if len(valid_ids) < 2:
        return out, bridged
    max_cells = max(1, int(np.floor(p["bridge_max_gap"] / p["cell"] + 1e-9)))
    for left, right in zip(valid_ids[:-1], valid_ids[1:]):
        missing = right - left - 1
        if missing <= 0 or missing > max_cells:
            continue
        span = centers[right] - centers[left]
        if span <= 0:
            continue
        dz = abs(surface[right] - surface[left])
        if dz <= p["bridge_max_dz"] and dz / span <= p["max_slope"]:
            ids = np.arange(left + 1, right)
            out[ids] = np.interp(centers[ids], [centers[left], centers[right]], [surface[left], surface[right]])
            bridged[ids] = True
    return out, bridged


def detect_bituminous_road(centers, surface, counts, p):
    surface, bridged = bridge_surface_gaps(centers, surface, counts, p)
    seed = (np.abs(centers) <= p["seed_halfwidth"]) & np.isfinite(surface)
    if seed.sum() < 3:
        raise ValueError("Punti insufficienti intorno alla traiettoria per inizializzare il bitume")
    a, b, rmse = fit_road_ransac(centers[seed], surface[seed], p["ransac"])
    compatible = np.isfinite(surface) & (np.abs(surface - (a * centers + b)) <= p["model_tolerance"])
    seed_ids = np.where(seed & compatible)[0]
    if len(seed_ids) == 0:
        raise ValueError("Il seed centrale non è compatibile con il piano stradale")
    accepted = set(seed_ids.tolist())
    left = int(seed_ids.min())
    right = int(seed_ids.max())
    for direction in (-1, 1):
        current = left if direction < 0 else right
        previous = current
        gaps = 0
        while True:
            current += direction
            if current < 0 or current >= len(centers):
                break
            if not compatible[current]:
                gaps += 1
                if gaps > p["gap_cells"]:
                    break
                continue
            dx = abs(centers[current] - centers[previous])
            dz = abs(surface[current] - surface[previous])
            local_slope = dz / dx if dx > 0 else np.inf
            if dz > p["max_step"] or local_slope > p["max_slope"]:
                gaps += 1
                if gaps > p["gap_cells"]:
                    break
                continue
            accepted.add(current)
            previous = current
            gaps = 0
    accepted = np.array(sorted(accepted), dtype=int)
    if len(accepted) < 3:
        raise ValueError("Superficie bitumata non riconosciuta")
    left_x = float(centers[accepted.min()] - p["cell"] / 2.0)
    right_x = float(centers[accepted.max()] + p["cell"] / 2.0)
    road_x = centers[accepted]
    road_z = surface[accepted]
    order = np.argsort(road_x)
    road_x, road_z = road_x[order], road_z[order]
    road_bridged = bridged[accepted][order]
    return left_x, right_x, road_x, road_z, road_bridged, a, b, rmse


def road_height(values, road_x, road_z):
    return np.interp(values, road_x, road_z, left=road_z[0], right=road_z[-1])


def build_obstacle_profile(x, z, road_x, road_z, left_x, right_x, p):
    """Profilo ostacoli: per ogni cella, l'altezza al 5 percentile sopra il piano."""
    heights = z - road_height(x, road_x, road_z)
    mask = (x >= left_x) & (x <= right_x) & (heights >= p["hmin"]) & (heights <= p["hmax"])
    edges = np.arange(left_x, right_x + p["obstacle_bin"], p["obstacle_bin"])
    centers = (edges[:-1] + edges[1:]) * 0.5
    clearance = np.full(len(centers), np.nan, dtype=float)
    obstacle_z = np.full(len(centers), np.nan, dtype=float)
    xo, zo, ho = x[mask], z[mask], heights[mask]
    if len(xo) == 0:
        return centers, clearance, obstacle_z
    if len(xo) < 50000:
        for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
            inside = (xo >= lo) & (xo < hi)
            if np.count_nonzero(inside) < p["min_points"]:
                continue
            local_h = ho[inside]
            local_z = zo[inside]
            target = float(np.percentile(local_h, p.get("obstacle_percentile", 5.0)))
            pos = int(np.argmin(np.abs(local_h - target)))
            clearance[i] = float(local_h[pos])
            obstacle_z[i] = float(local_z[pos])
        return centers, clearance, obstacle_z
    ids = np.floor((xo - left_x) / p["obstacle_bin"]).astype(np.int32)
    valid = (ids >= 0) & (ids < len(centers))
    ids, zo, ho = ids[valid], zo[valid], ho[valid]
    order = np.argsort(ids, kind='stable')
    ids, zo, ho = ids[order], zo[order], ho[order]
    unique, starts, nums = np.unique(ids, return_index=True, return_counts=True)
    for bin_id, first, num in zip(unique, starts, nums):
        if num < p["min_points"]:
            continue
        local_h = ho[first:first + num]
        target = float(np.percentile(local_h, p.get("obstacle_percentile", 5.0)))
        pos = first + int(np.argmin(np.abs(local_h - target)))
        clearance[bin_id] = float(ho[pos])
        obstacle_z[bin_id] = float(zo[pos])
    return centers, clearance, obstacle_z


def evaluate_vehicle_corridor(obstacle_x, clearance, obstacle_z, left_x, right_x, p):
    """Posizione del corridoio del mezzo che massimizza l'altezza libera."""
    corridor_width = p["vehicle_width"] + 2.0 * p["margin"]
    if right_x - left_x < corridor_width:
        return None, "CARREGGIATA TROPPO STRETTA"
    if p["vehicle_mode"] == "Centrata sulla traiettoria":
        centers = np.asarray([0.0])
    else:
        centers = np.arange(left_x + corridor_width / 2.0,
                            right_x - corridor_width / 2.0 + p["center_step"] * 0.5,
                            p["center_step"])
    centers = centers[((centers - corridor_width / 2.0) >= left_x) &
                      ((centers + corridor_width / 2.0) <= right_x)]
    if centers.size == 0:
        return None, "CORRIDOIO NON POSIZIONABILE"
    best = None
    if centers.size * len(obstacle_x) < 200000:
        for center in centers:
            inside = ((obstacle_x >= center - corridor_width / 2.0) &
                      (obstacle_x <= center + corridor_width / 2.0) & np.isfinite(clearance))
            if not np.any(inside):
                candidate = (np.inf, float(center), np.nan, np.nan)
            else:
                ids = np.where(inside)[0]
                pos = ids[int(np.argmin(clearance[inside]))]
                candidate = (float(clearance[pos]), float(center), float(obstacle_x[pos]), float(obstacle_z[pos]))
            if best is None or candidate[0] > best[0]:
                best = candidate
    else:
        finite = np.isfinite(clearance)
        fx, fc, fz = obstacle_x[finite], clearance[finite], obstacle_z[finite]
        if fx.size == 0:
            best = (np.inf, float(centers[0]), np.nan, np.nan)
        else:
            starts = np.searchsorted(fx, centers - corridor_width / 2.0, side='left')
            ends = np.searchsorted(fx, centers + corridor_width / 2.0, side='right')
            best_h, best_center, best_x, best_z = -np.inf, None, np.nan, np.nan
            for center, first, last in zip(centers, starts, ends):
                if first >= last:
                    h, cx, cz = np.inf, np.nan, np.nan
                else:
                    pos = first + int(np.argmin(fc[first:last]))
                    h, cx, cz = float(fc[pos]), float(fx[pos]), float(fz[pos])
                if h > best_h:
                    best_h, best_center, best_x, best_z = h, float(center), cx, cz
            best = (best_h, best_center, best_x, best_z)
    return best, "LIBERO" if np.isinf(best[0]) else "OK"


def evaluate_bitumen_clearance(obstacle_x, clearance, obstacle_z, left_x, right_x):
    """Altezza libera minima sull'intera superficie bitumata riconosciuta."""
    inside = (obstacle_x >= left_x) & (obstacle_x <= right_x) & np.isfinite(clearance)
    ids = np.where(inside)[0]
    if len(ids) == 0:
        return (np.inf, (left_x + right_x) / 2.0, np.nan, np.nan), "LIBERO SU BITUME"
    local = ids[int(np.argmin(clearance[ids]))]
    center = (left_x + right_x) / 2.0  # v22: centro fisso sull'asse -> falsi "fuori corridoio"
    return (float(clearance[local]), center, float(obstacle_x[local]), float(obstacle_z[local])), "OK - ALTEZZA SU BITUME"


# --- 2.5b Motore v23: piano viabile, ostacoli e verifica del mezzo --------------------------
ROAD_METHOD_NEW = "Geometria + intensità"
ROAD_METHOD_LEGACY = "Automatico da traiettoria"
ROAD_METHOD_MANUAL = "Intervallo manuale"
ROAD_METHODS = [ROAD_METHOD_NEW, ROAD_METHOD_LEGACY, ROAD_METHOD_MANUAL]
ROAD_DEFAULTS = {
    "curb_step": 0.05, "roughness_max": 0.02, "max_empty_gap": 0.30, "max_occlusion": 4.0,
    "marking_max": 0.60, "intensity_k": 3.0, "barrier_max_height": 1.2, "use_intensity": True,
    "stop_at_edge_line": False, "cluster_radius": 0.30, "cluster_min_points": 10, "exclude_grounded": True,
    "vehicle_max_height": 4.3, "vehicle_max_width": 3.2, "required_height": 0.0, "vertical_margin": 0.10,
    "seed_tolerance": 0.03, "ground_band": 0.08, "ground_reach": 1.3,
}
VERDICT_PASS, VERDICT_LIMIT, VERDICT_FAIL = "PASSA", "AL LIMITE", "NON PASSA"


def _rp(p, key):
    value = p.get(key)
    return ROAD_DEFAULTS[key] if value is None else value


def section_cell_stats(x, z, intensity, p):
    """Statistiche per cella trasversale: quota del suolo (percentile), rugosità, intensità
    mediana del suolo, punti di oggetti appoggiati (0,25-1,2 m) e cima dell'oggetto in piedi."""
    cell = float(p["cell"])
    edges = np.arange(p["xmin"], p["xmax"] + cell, cell)
    centers = (edges[:-1] + edges[1:]) * 0.5
    n = len(centers)
    out = {"centers": centers, "count": np.zeros(n, dtype=np.int32), "surface": np.full(n, np.nan),
           "rough": np.zeros(n), "inten": np.full(n, np.nan), "low_obj": np.zeros(n, dtype=np.int32),
           "veh_obj": np.zeros(n, dtype=np.int32), "stand_top": np.zeros(n)}
    ids = np.floor((x - p["xmin"]) / cell).astype(np.int64)
    inside = (ids >= 0) & (ids < n)
    if not inside.any():
        return out
    ids_in, z_in = ids[inside], z[inside]
    i_in = np.asarray(intensity, dtype=float)[inside] if intensity is not None else None
    order = np.lexsort((z_in, ids_in))
    ids_s, z_s = ids_in[order], z_in[order]
    i_s = i_in[order] if i_in is not None else None
    unique, starts, counts = np.unique(ids_s, return_index=True, return_counts=True)
    band = float(_rp(p, "ground_band"))
    for cid, start, cnt in zip(unique, starts, counts):
        zz = z_s[start:start + cnt]
        zl = float(np.percentile(zz, p["percentile"]))
        out["surface"][cid] = zl
        out["count"][cid] = cnt
        ground = zz <= zl + band
        g = zz[ground]
        out["rough"][cid] = float(np.std(g)) if len(g) >= 3 else 0.0
        if i_s is not None:
            values = i_s[start:start + cnt][ground]
            if len(values):
                out["inten"][cid] = float(np.median(values))
        rel = zz - zl
        out["low_obj"][cid] = int(np.count_nonzero((rel > 0.25) & (rel <= 1.2)))
        out["veh_obj"][cid] = int(np.count_nonzero((rel > 0.25) & (rel <= 2.8)))  # carrozzeria/tetto di auto e furgoni
        above = rel[rel > band]
        if len(above):
            seq = np.concatenate(([band], above))
            jumps = np.flatnonzero(np.diff(seq) > 0.3)
            top = seq[-1] if len(jumps) == 0 else seq[jumps[0]]
            out["stand_top"][cid] = float(top) if top > band else 0.0
    return out


def detect_road_surface(x, z, intensity, p):
    """Piano viabile v23. Cresce dalla traiettoria cella per cella con un modello locale e si
    ferma al primo bordo fisico (cordolo, gradino o scarpata, barriera, superficie irregolare)
    o al cambio di materiale rilevato dall'intensità. Attraversa la segnaletica, piccoli vuoti
    e i veicoli in transito (oggetti alti e larghi oltre i quali il piano riprende)."""
    # cella adattiva alla densità: almeno ~8 punti per cella vicino all'asse (rilievi radi o lontani)
    cell = float(p["cell"])
    density = np.count_nonzero(np.abs(x) <= p["seed_halfwidth"]) / max(2.0 * p["seed_halfwidth"], 1e-6)
    if density > 0:
        cell = float(np.clip(max(cell, 8.0 / density), cell, 0.5))
    st = section_cell_stats(x, z, intensity, dict(p, cell=cell))
    centers, count, surface = st["centers"], st["count"], st["surface"]
    rough, inten, low_obj, stand_top = st["rough"], st["inten"], st["low_obj"], st["stand_top"]
    veh_obj = st["veh_obj"]
    n = len(centers)
    valid = count >= 2
    seed = valid & (np.abs(centers) <= p["seed_halfwidth"]) & (low_obj < 3)
    if seed.sum() < 3:
        raise ValueError("Punti insufficienti intorno alla traiettoria per inizializzare il piano viabile")
    seed_tol = float(_rp(p, "seed_tolerance"))
    a, b, rmse = fit_road_ransac(centers[seed], surface[seed], seed_tol)
    seed_ids = np.flatnonzero(seed & (np.abs(surface - (a * centers + b)) <= max(2 * seed_tol, 3 * rmse)))
    if len(seed_ids) < 3:
        raise ValueError("La zona intorno alla traiettoria non è un piano stradale riconoscibile")

    use_int = intensity is not None and bool(_rp(p, "use_intensity"))
    tol_bright = tol_dark = None
    asphalt_ref = np.nan
    if use_int:
        values = inten[seed_ids]
        values = values[np.isfinite(values)]
        if len(values) >= 3:
            med = np.median(values)
            mad = 1.4826 * np.median(np.abs(values - med))
            clean = values[values <= med + 3 * max(mad, 1e-6)]  # esclude la segnaletica nel seed
            med = float(np.median(clean))
            mad = float(1.4826 * np.median(np.abs(clean - med)))
            asphalt_ref = med
            tol_bright = max(float(_rp(p, "intensity_k")) * mad / med if med > 0 else 0.0, 0.25)
            tol_dark = min(0.9, tol_bright * 1.4)
        else:
            use_int = False

    curb = float(_rp(p, "curb_step"))
    # soglia di rugosità adattiva: il rumore del laser sull'asfalto vicino all'asse varia da sensore a sensore
    rough_max = max(float(_rp(p, "roughness_max")), 2.5 * float(np.median(rough[seed_ids])))
    gap_max = int(np.floor(float(_rp(p, "max_empty_gap")) / cell + 1e-9))
    occl_max = int(np.floor(float(_rp(p, "max_occlusion")) / cell + 1e-9))
    mark_max = int(np.floor(float(_rp(p, "marking_max")) / cell + 1e-9))
    barrier_h = float(_rp(p, "barrier_max_height"))
    allow_gaps = bool(p.get("bridge_gaps", True))
    window = max(3, int(round(0.8 / cell)))
    resume = max(3, int(round(0.5 / cell)))

    kind = {int(i): "misurato" for i in seed_ids}
    road_z = {int(i): float(surface[i]) for i in seed_ids}
    reasons = {}

    def state(i, slope, icpt, ref):
        if count[i] < 2:
            return "vuoto"
        r = surface[i] - (slope * centers[i] + icpt)
        if low_obj[i] >= 3 or r > 0.30:
            return "oggetto"
        if abs(r) > curb:
            return "gradino"
        if rough[i] > rough_max:
            return "ruvido"
        if ref is not None and np.isfinite(inten[i]):
            if inten[i] > ref * (1 + tol_bright):
                return "chiaro"
            if inten[i] < ref * (1 - tol_dark):
                return "scuro"
        return "ok"

    def resumes(j, direction, slope, icpt, distance):
        """Il piano riprende in j: celle consecutive con punti, senza oggetti, regolari e
        complanari al modello estrapolato (la segnaletica è ammessa: conta la geometria)."""
        allowance = curb + 0.03 * distance  # ammette variazioni di pendenza trasversale fino al 3%
        for t in range(resume):
            i = j + t * direction
            if not 0 <= i < n or count[i] < 2 or low_obj[i] >= 3 or rough[i] > rough_max:
                return False
            if abs(surface[i] - (slope * centers[i] + icpt)) > allowance:
                return False
        return True

    for direction, side in ((-1, "sx"), (1, "dx")):
        ordered = sorted(kind, reverse=direction < 0)
        ref_hist = [inten[i] for i in ordered if use_int and np.isfinite(inten[i]) and kind[i] == "misurato"]
        k = ordered[-1]
        reason = "limite di ricerca"
        while True:
            nxt = k + direction
            if not 0 <= nxt < n:
                break
            recent = sorted(kind, reverse=direction < 0)[-window:]
            xs = centers[recent]
            zs = np.array([road_z[i] for i in recent])
            if len(xs) >= 2 and np.ptp(xs) > 0:
                slope, icpt = np.polyfit(xs, zs, 1)
            else:
                slope, icpt = a, zs[-1] - a * xs[-1]
            ref = float(np.median(ref_hist[-20:])) if use_int and ref_hist else None
            s = state(nxt, slope, icpt, ref)
            if s == "ok":
                kind[nxt] = "misurato"
                road_z[nxt] = float(surface[nxt])
                if use_int and np.isfinite(inten[nxt]):
                    ref_hist.append(inten[nxt])
                k = nxt
                continue

            def span(accepted_states, limit):
                cells, j = [], nxt
                while 0 <= j < n and len(cells) < limit and state(j, slope, icpt, ref) in accepted_states:
                    cells.append(j)
                    j += direction
                return cells, j

            def bridge(cells, label):
                for i in cells:
                    kind[i] = label
                    road_z[i] = float(slope * centers[i] + icpt)

            def resumed_at(j, cells):
                return 0 <= j < n and resumes(j, direction, slope, icpt, abs(centers[j] - centers[k]))

            # Ogni caso guarda solo cio che segue immediatamente il bordo raggiunto.
            if s == "chiaro":  # segnaletica (stretta) oppure materiale diverso (largo)
                cells, j = span({"chiaro"}, mark_max + 1)
                if len(cells) <= mark_max:
                    for i in cells:
                        kind[i] = "segnaletica"
                        road_z[i] = float(surface[i])
                    k = cells[-1]
                    continue
                reason = "cambio di materiale (intensità)"
                break
            if s == "vuoto":
                cells, j = span({"vuoto"}, occl_max + 1)
                if allow_gaps and len(cells) <= occl_max and resumed_at(j, cells):
                    bridge(cells, "vuoto" if len(cells) <= gap_max else "occlusione")
                    k = cells[-1]
                    continue
                reason = "assenza di punti"
                break
            if s == "oggetto":  # veicolo in transito (alto e largo, il piano riprende) o barriera
                cells, j = [], nxt
                while 0 <= j < n and len(cells) <= occl_max:
                    st_j = state(j, slope, icpt, ref)
                    if st_j in ("oggetto", "vuoto") or (st_j != "vuoto" and veh_obj[j] >= 3):
                        cells.append(j)  # fianchi, zona occlusa o carrozzeria sopra il piano
                        j += direction
                    else:
                        break
                tops = [float(surface[i] + stand_top[i] - (slope * centers[i] + icpt)) for i in cells if count[i] >= 2]
                top = max(tops) if tops else 0.0
                if top > barrier_h and len(cells) * cell >= 1.0 and len(cells) <= occl_max and resumed_at(j, cells):
                    bridge(cells, "veicolo")
                    k = cells[-1]
                    continue
                body = [i for i in cells if count[i] >= 2 and (low_obj[i] >= 3 or
                        surface[i] - (slope * centers[i] + icpt) > 0.30)]  # il veicolo finisce con un fianco o un'occlusione
                if top > barrier_h and body and abs(centers[body[-1]] - centers[cells[0]]) + cell >= 1.0:
                    # veicolo con la strada oltre non visibile (ombra fino al bordo): la sua impronta
                    # è comunque strada; il piano si ferma al suo lato lontano
                    bridge(cells[:cells.index(body[-1]) + 1], "veicolo")
                    k = body[-1]
                    reason = "veicolo (oltre non visibile)"
                    break
                reason = "barriera" if top <= barrier_h else "oggetto a terra"
                break
            # gradino, superficie irregolare o materiale scuro: tollerati solo se isolati
            cells, j = span({s}, 3)
            if len(cells) <= (1 if s == "gradino" else 2) and resumed_at(j, cells):
                bridge(cells, "anomalia")
                k = cells[-1]
                continue
            if s == "gradino":
                i0 = cells[0]
                reason = "cordolo / gradino" if surface[i0] > slope * centers[i0] + icpt else "dislivello / scarpata"
            elif s == "ruvido":
                # una cella "ruvida" seguita da un gradino è la faccia di un cordolo
                ahead = [surface[i] - (slope * centers[i] + icpt) for i in
                         (nxt + t * direction for t in range(1, 4)) if 0 <= i < n and count[i] >= 2]
                if any(r_ > curb for r_ in ahead):
                    reason = "cordolo / gradino"
                elif any(r_ < -curb for r_ in ahead):
                    reason = "dislivello / scarpata"
                else:
                    reason = "superficie irregolare (erba, ghiaia)"
            else:
                reason = "cambio di materiale (intensità)"
            break
        reasons[side] = reason

    if bool(_rp(p, "stop_at_edge_line")) and use_int:
        for direction, side in ((-1, "sx"), (1, "dx")):
            ordered = sorted(kind, reverse=direction < 0)
            edge = ordered[-1]
            marks = [i for i in ordered if kind[i] == "segnaletica" and abs(centers[i] - centers[edge]) <= 2.0]
            if marks:
                outer = marks[-1]
                for i in ordered:
                    if (i - outer) * direction > 0:
                        kind.pop(i)
                        road_z.pop(i)
                reasons[side] = "linea di margine"

    ids = np.array(sorted(kind))
    full = np.arange(ids.min(), ids.max() + 1)
    measured = np.array([i for i in ids if kind[i] in ("misurato", "segnaletica")])
    interior = np.setdiff1d(full, ids)
    for i in interior:  # buchi interni (es. celle scartate nel seed): interpolati
        kind[int(i)] = "interno"
    road_x = centers[full]
    zvals = np.array([road_z.get(int(i), np.nan) for i in full])
    if len(measured) >= 2 and np.isnan(zvals).any():
        zvals[np.isnan(zvals)] = np.interp(road_x[np.isnan(zvals)], centers[measured], surface[measured])
    bridged = np.array([kind[int(i)] not in ("misurato", "segnaletica") for i in full])
    if len(full) < 3:
        raise ValueError("Piano viabile non riconosciuto")
    return {"left_x": float(road_x[0] - cell / 2.0), "right_x": float(road_x[-1] + cell / 2.0),
            "road_x": road_x, "road_z": zvals, "road_bridged": bridged,
            "cell_kind": [kind[int(i)] for i in full], "a": a, "b": b, "rmse": rmse,
            "stop_left": reasons.get("sx", ""), "stop_right": reasons.get("dx", ""),
            "intensity_used": bool(use_int), "asphalt_intensity": asphalt_ref}


def segment_above_road(x, z, intensity, road, p):
    """Raggruppa i punti sopra il piano viabile in oggetti connessi (piano X-quota) e decide
    quali escludere: rumore (gruppi piccoli e compatti) e veicoli (oggetti appoggiati sulla
    carreggiata, non più alti né più larghi di un veicolo stradale)."""
    left_x, right_x = road["left_x"], road["right_x"]
    rel = z - road_height(x, road["road_x"], road["road_z"])
    lateral = 2.0
    candidate = (rel >= 0.15) & (rel <= p["hmax"] + 1.0) & (x >= left_x - lateral) & (x <= right_x + lateral)
    idx = np.flatnonzero(candidate)
    labels = np.full(len(x), -1, dtype=np.int64)
    components = []
    if idx.size == 0:
        return labels, components, rel
    grid = max(float(_rp(p, "cluster_radius")), 0.05) / 2.0
    keys = np.column_stack((np.floor(x[idx] / grid), np.floor(rel[idx] / grid))).astype(np.int64)
    cells, inverse = np.unique(keys, axis=0, return_inverse=True)
    inverse = np.asarray(inverse).ravel()
    if len(cells) > 1:
        pairs = cKDTree(cells.astype(float)).query_pairs(r=2.01, output_type='ndarray')
        graph = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(cells), len(cells)))
        _, cell_labels = connected_components(graph, directed=False)
    else:
        cell_labels = np.zeros(1, dtype=np.int64)
    point_labels = cell_labels[inverse]
    labels[idx] = point_labels
    vehicle_cells = [cx for cx, k in zip(road["road_x"], road.get("cell_kind", [])) if k == "veicolo"]
    min_pts = int(_rp(p, "cluster_min_points"))
    reach = float(_rp(p, "ground_reach"))
    exclude_grounded = bool(_rp(p, "exclude_grounded"))
    vmax_h, vmax_w = float(_rp(p, "vehicle_max_height")), float(_rp(p, "vehicle_max_width"))
    order = np.argsort(point_labels, kind='stable')
    uniq, starts, cnts = np.unique(point_labels[order], return_index=True, return_counts=True)
    for label, start, cnt in zip(uniq, starts, cnts):
        members = idx[order[start:start + cnt]]
        xs, rs = x[members], rel[members]
        x0, x1, r0, r1 = float(xs.min()), float(xs.max()), float(rs.min()), float(rs.max())
        low = rs <= reach
        on_road = (xs >= left_x) & (xs <= right_x)
        # appoggiato sulla carreggiata: base per lo più sul piano, oppure dove il piano è stato
        # ricostruito sotto un veicolo (impronta occlusa). Un palo sul marciapiede non lo è.
        grounded_on = bool(low.any() and np.mean(on_road[low]) >= 0.5) or (
            r0 <= 2.0 and any(x0 - 0.2 <= cx <= x1 + 0.2 for cx in vehicle_cells))
        grounded_off = bool(np.any(low & ~on_road))
        span = max(0.0, min(x1, right_x) - max(x0, left_x))
        median_i = float(np.median(np.asarray(intensity)[members])) if intensity is not None else np.nan
        if r1 < p["hmin"]:
            decision = "basso"  # sotto la quota di ricerca: non può essere un ostacolo
        elif cnt < min_pts and (x1 - x0) < 1.0 and (r1 - r0) < 1.0:
            decision = "rumore"
        elif exclude_grounded and grounded_on and r1 <= vmax_h and (x1 - x0) <= vmax_w:
            decision = "veicolo"
        else:
            decision = "ostacolo"
        components.append({"label": int(label), "n": int(cnt), "x0": x0, "x1": x1, "r0": r0, "r1": r1,
                           "grounded_on_road": grounded_on, "grounded_off_road": grounded_off,
                           "span_on_road": span, "intensity": median_i, "decision": decision})
    return labels, components, rel


def _excluded_summary(components, left_x, right_x):
    vehicles = [c for c in components if c["decision"] == "veicolo" and c["x1"] >= left_x and c["x0"] <= right_x]
    noise = [c for c in components if c["decision"] == "rumore" and c["x1"] >= left_x and c["x0"] <= right_x]
    parts = []
    if vehicles:
        parts.append(f"veicoli: {len(vehicles)} (fino a {max(c['r1'] for c in vehicles):.2f} m)")
    if noise:
        parts.append(f"rumore: {len(noise)} gruppi")
    return "; ".join(parts)


def classify_obstacle_v23(result, components, labels, rel, x, p):
    """Tipo dell'ostacolo critico ricavato dall'oggetto (gruppo di punti) che lo contiene."""
    vehicle = result.get("vehicle")
    excluded = result.get("excluded_summary", "")
    if not vehicle or not np.isfinite(vehicle[0]):
        result["obstacle_class"] = "LIBERO"
        result["filter_reason"] = "Nessun ostacolo sopra il piano viabile" + (f" (esclusi {excluded})" if excluded else "")
        result["false_positive_suspect"] = False
        return
    h, _center, cx, _cz = vehicle
    kept = np.flatnonzero(np.isin(labels, [c["label"] for c in components if c["decision"] == "ostacolo"]))
    if kept.size == 0:
        result["obstacle_class"] = "OSTACOLO"
        result["filter_reason"] = ""
        result["false_positive_suspect"] = True
        return
    nearest = kept[int(np.argmin(np.hypot(x[kept] - cx, rel[kept] - h)))]
    comp = next(c for c in components if c["label"] == labels[nearest])
    width_road = max(result["road_right"] - result["road_left"], 1e-6)
    thickness, extent = comp["r1"] - comp["r0"], comp["x1"] - comp["x0"]
    if thickness <= 0.25 and extent >= 2.0 and comp["n"] / max(extent, 1e-6) < 60:
        cls = "CAVO / LINEA AEREA"   # sottile, lungo e rado (prima del test sulla copertura)
    elif comp["span_on_road"] >= 0.7 * width_road:
        cls = "STRUTTURA SULLA CARREGGIATA"
    elif comp["grounded_off_road"]:
        cls = "OGGETTO SPORGENTE DAL BORDO"
    elif comp["grounded_on_road"]:
        cls = "OGGETTO A TERRA SULLA CARREGGIATA"
    else:
        cls = "OGGETTO SOSPESO"
    reason = f"{comp['n']} punti, largo {extent:.2f} m, spesso {thickness:.2f} m"
    asphalt = result.get("asphalt_intensity", np.nan)
    if np.isfinite(comp["intensity"]) and np.isfinite(asphalt) and comp["intensity"] >= 3 * asphalt:
        reason += "; intensità molto alta (probabile segnaletica)"
    suspect = comp["n"] < 20 and cls != "CAVO / LINEA AEREA"
    if cls == "OGGETTO A TERRA SULLA CARREGGIATA":
        suspect = True
        reason += "; appoggiato sul piano ma più alto o largo di un veicolo: verificare"
    if excluded:
        reason += f"; esclusi {excluded}"
    result["obstacle_class"] = cls
    result["filter_reason"] = reason
    result["false_positive_suspect"] = suspect
    result["ground_connected"] = bool(comp["grounded_on_road"] or comp["grounded_off_road"])
    result["estimated_object_width"] = extent


def transit_verdict(result, required, margin):
    """Esito della verifica di transito del mezzo e margine sull'altezza (m)."""
    if not required or required <= 0:
        return "", np.nan
    vehicle = result.get("vehicle")
    status = str(result.get("status", ""))
    if vehicle is None:
        if status in ("CARREGGIATA TROPPO STRETTA", "CORRIDOIO NON POSIZIONABILE"):
            return VERDICT_FAIL + " (larghezza)", np.nan
        return "", np.nan
    h = float(vehicle[0])
    if not np.isfinite(h):
        return VERDICT_PASS, np.nan
    m = h - required
    if m >= margin:
        return VERDICT_PASS, m
    if m >= 0:
        return VERDICT_LIMIT, m
    return VERDICT_FAIL, m


def _evaluate_corridor_or_road(obstacle_x, clearance, obstacle_z, left_x, right_x, p):
    if p.get("vehicle_enabled", True):
        vehicle, status = evaluate_vehicle_corridor(obstacle_x, clearance, obstacle_z, left_x, right_x, p)
        return vehicle, status, p["vehicle_width"] + 2 * p["margin"], "CORRIDOIO MEZZO"
    vehicle, status = evaluate_bitumen_clearance(obstacle_x, clearance, obstacle_z, left_x, right_x)
    return vehicle, status, right_x - left_x, "INTERO PIANO BITUMATO"


def _analyze_clearance_v23(pts, p, filename, intensity):
    x, z = pts[:, 0], pts[:, 1]
    road = detect_road_surface(x, z, intensity, p)
    left_x, right_x = road["left_x"], road["right_x"]
    labels, components, rel = segment_above_road(x, z, intensity, road, p)
    kept_labels = [c["label"] for c in components if c["decision"] == "ostacolo"]
    keep = np.isin(labels, kept_labels)
    excluded_mask = np.isin(labels, [c["label"] for c in components if c["decision"] in ("veicolo", "rumore")])
    # Un punto isolato che "pende" sotto una superficie più densa dello stesso oggetto (es. rumore
    # appena sotto un impalcato) non definisce l'altezza. I punti di cavi e oggetti radi restano.
    for comp in components:
        if comp["decision"] != "ostacolo" or comp["n"] < 4:
            continue
        members = np.flatnonzero(labels == comp["label"])
        coords = np.column_stack((x[members], rel[members]))
        tree = cKDTree(coords)
        isolated = tree.query_ball_point(coords, r=0.15, return_length=True) < 2
        for local in np.flatnonzero(isolated):
            px, pz = coords[local]
            above = (np.abs(coords[:, 0] - px) <= 0.15) & (coords[:, 1] > pz + 0.05) & (coords[:, 1] <= pz + 0.5)
            if np.count_nonzero(above) >= 3:
                keep[members[local]] = False
    # il rumore è già escluso a livello di oggetto: 1 punto per cella basta (i cavi restano visibili)
    # e si usa il punto più basso della cella (stima prudente dell'altezza libera)
    p_kept = dict(p, min_points=1, obstacle_percentile=0.0)
    obstacle_x, clearance, obstacle_z = build_obstacle_profile(x[keep], z[keep], road["road_x"], road["road_z"],
                                                               left_x, right_x, p_kept)
    vehicle, status, corridor_width, mode = _evaluate_corridor_or_road(obstacle_x, clearance, obstacle_z,
                                                                       left_x, right_x, p)
    raw_x, raw_c, raw_z = build_obstacle_profile(x, z, road["road_x"], road["road_z"], left_x, right_x, p)
    raw_vehicle, _s, _w, _m = _evaluate_corridor_or_road(raw_x, raw_c, raw_z, left_x, right_x, p)
    result = {"file": filename, "points": pts, "intensity": None if intensity is None else np.asarray(intensity, dtype=np.float32),
              "excluded_mask": excluded_mask, "road_x": road["road_x"], "road_z": road["road_z"],
              "road_bridged": road["road_bridged"], "road_left": left_x, "road_right": right_x,
              "road_width": right_x - left_x, "a": road["a"], "b": road["b"], "rmse": road["rmse"],
              "obstacle_x": obstacle_x, "clearance": clearance, "obstacle_z": obstacle_z, "vehicle": vehicle,
              "status": status, "persistent": True, "corridor_width": corridor_width, "calculation_mode": mode,
              "vehicle_enabled": p.get("vehicle_enabled", True), "vehicle_width": p.get("vehicle_width", np.nan),
              "stop_left": road["stop_left"], "stop_right": road["stop_right"],
              "road_method": ROAD_METHOD_NEW + (" (con intensità)" if road["intensity_used"] else " (solo geometria)"),
              "intensity_used": road["intensity_used"], "asphalt_intensity": road["asphalt_intensity"],
              "height_unfiltered": float(raw_vehicle[0]) if raw_vehicle else np.nan,
              "excluded_summary": _excluded_summary(components, left_x, right_x), "classified_v23": True}
    classify_obstacle_v23(result, components, labels, rel, x, p)
    return result


def analyze_clearance_points(pts, p, filename="", intensity=None):
    """Analisi completa di una sezione (array Nx2 di X trasversale e quota, intensità facoltativa)."""
    if p.get("detection_mode") == ROAD_METHOD_NEW:
        try:
            result = _analyze_clearance_v23(pts, p, filename, intensity)
        except ValueError as exc:
            result = _analyze_clearance_legacy(pts, dict(p, detection_mode=ROAD_METHOD_LEGACY), filename)
            result["road_method"] = ROAD_METHOD_LEGACY + " (ripiego: " + str(exc) + ")"
    else:
        result = _analyze_clearance_legacy(pts, p, filename)
        result["road_method"] = p.get("detection_mode", ROAD_METHOD_LEGACY)
        result["intensity"] = None if intensity is None else np.asarray(intensity, dtype=np.float32)
    required = float(_rp(p, "required_height"))
    margin = float(_rp(p, "vertical_margin"))
    result["required_height"] = required if required > 0 else np.nan
    result["vertical_margin"] = margin if required > 0 else np.nan
    result["vehicle_width"] = p.get("vehicle_width", np.nan)
    result["verdict"], result["height_margin"] = transit_verdict(result, required, margin)
    return result


def _analyze_clearance_legacy(pts, p, filename=""):
    """Metodo v22 (piano bitumato da traiettoria o intervallo manuale)."""
    x, z = pts[:, 0], pts[:, 1]
    centers, surface, counts = build_surface_bins(x, z, p)
    if p["detection_mode"] == "Intervallo manuale":
        valid = np.isfinite(surface) & (counts > 0)
        if valid.sum() < 3:
            raise ValueError("Piano stradale manuale privo di punti sufficienti")
        road_x, road_z = centers[valid], surface[valid]
        road_bridged = np.zeros(len(road_x), dtype=bool)
        left_x, right_x = p["xmin"], p["xmax"]
        a, b, rmse = fit_road_ransac(road_x, road_z, p["ransac"])
    else:
        left_x, right_x, road_x, road_z, road_bridged, a, b, rmse = detect_bituminous_road(centers, surface, counts, p)
    obstacle_x, clearance, obstacle_z = build_obstacle_profile(x, z, road_x, road_z, left_x, right_x, p)
    if p.get("vehicle_enabled", True):
        vehicle, status = evaluate_vehicle_corridor(obstacle_x, clearance, obstacle_z, left_x, right_x, p)
        corridor_width = p["vehicle_width"] + 2 * p["margin"]
        calculation_mode = "CORRIDOIO MEZZO"
    else:
        vehicle, status = evaluate_bitumen_clearance(obstacle_x, clearance, obstacle_z, left_x, right_x)
        corridor_width = right_x - left_x
        calculation_mode = "INTERO PIANO BITUMATO"
    return {"file": filename, "points": pts, "road_x": road_x, "road_z": road_z, "road_bridged": road_bridged,
            "road_left": left_x, "road_right": right_x, "road_width": right_x - left_x,
            "a": a, "b": b, "rmse": rmse, "obstacle_x": obstacle_x, "clearance": clearance,
            "obstacle_z": obstacle_z, "vehicle": vehicle, "status": status, "persistent": True,
            "corridor_width": corridor_width, "calculation_mode": calculation_mode,
            "vehicle_enabled": p.get("vehicle_enabled", True)}


def analyze_section_file(path, p):
    """Analizza una sezione DXF, LAS/LAZ o CSV (con l'intensità quando presente)."""
    points, intensity, meta = read_section_file(path)
    result = analyze_clearance_points(points, p, os.path.basename(path), intensity=intensity)
    result["section_meta"] = meta
    return result


analyze_clearance_dxf = analyze_section_file  # compatibilità con la v22


def classify_clearance_candidate(result, p):
    """Classificazione prudente: segnala i sospetti senza modificare l'altezza calcolata."""
    if result.get("classified_v23"):
        return  # classificazione già fatta dal motore v23 sull'oggetto
    vehicle = result.get("vehicle")
    if not vehicle or not np.isfinite(vehicle[0]):
        result["obstacle_class"] = "LIBERO"
        result["filter_reason"] = "Nessun ostacolo finito rilevato"
        result["false_positive_suspect"] = False
        return
    height, center, critical_x, critical_z = vehicle
    left, right = result.get("road_left", np.nan), result.get("road_right", np.nan)
    corridor_width = result.get("corridor_width", 0.0)
    corridor_left = center - corridor_width / 2.0
    corridor_right = center + corridor_width / 2.0
    edge_distance = (min(abs(critical_x - left), abs(right - critical_x))
                     if np.isfinite(left) and np.isfinite(right) else np.inf)
    points = result.get("points")
    ground_connected = False
    cluster_width = np.nan
    local_count = 0
    if points is not None and len(points) and np.isfinite(critical_x):
        x, z = points[:, 0], points[:, 1]
        rel = z - road_height(x, result["road_x"], result["road_z"])
        local = np.abs(x - critical_x) <= 1.6
        object_band = local & (rel >= 0.05) & (rel <= max(2.2, height + 0.5))
        # v22 contava solo fino a 4,5 m: ponti e portali risultavano "BASSA DENSITA"
        local_count = int(np.count_nonzero(local & (rel >= height - 0.10) & (rel <= height + 1.0)))
        if local_count:
            ox = x[object_band]
            cluster_width = float(np.percentile(ox, 95) - np.percentile(ox, 5))
        support = local & (rel >= 0.05) & (rel <= 0.45)
        ground_connected = np.count_nonzero(support) >= 5
    if np.isfinite(critical_x) and (critical_x < corridor_left - 0.15 or critical_x > corridor_right + 0.15):
        cls, reason, suspect = "LATERALE / FUORI CORRIDOIO", "Punto critico esterno al corridoio del mezzo", True
    elif edge_distance <= 0.25 and not result.get("vehicle_enabled", True):
        cls, reason, suspect = "OGGETTO LATERALE", "Criticità entro 0,25 m dal bordo bitumato", True
    elif ground_connected and np.isfinite(cluster_width) and 1.2 <= cluster_width <= 3.2 and height <= 4.5:
        cls, reason, suspect = ("POSSIBILE VEICOLO",
                                f"Cluster collegato al piano; larghezza stimata {cluster_width:.2f} m", True)
    elif local_count < max(3, p.get("min_points", 2)):
        cls, reason, suspect = "BASSA DENSITA", f"Solo {local_count} punti locali coerenti", True
    else:
        cls, reason, suspect = ("OSTACOLO DA VERIFICARE",
                                "Geometria non riconducibile con prudenza a un falso positivo", False)
    result["obstacle_class"] = cls
    result["filter_reason"] = reason
    result["false_positive_suspect"] = suspect
    result["ground_connected"] = ground_connected
    result["estimated_object_width"] = cluster_width


def refine_false_positive_classification(results, p):
    """Integra persistenza, posizione X e quota senza eliminare risultati."""
    tol_h = p.get("persistence_tolerance", 0.40)
    for i, result in enumerate(results):
        classify_clearance_candidate(result, p)
        vehicle = result.get("vehicle")
        if not vehicle or not np.isfinite(vehicle[0]):
            continue
        if result.get("classified_v23"):
            confirmed = 0
            for j in (i - 1, i + 1):
                other = results[j].get("vehicle") if 0 <= j < len(results) else None
                if other and np.isfinite(other[0]) and abs(other[0] - vehicle[0]) <= tol_h and \
                        np.isfinite(vehicle[2]) and np.isfinite(other[2]) and abs(other[2] - vehicle[2]) <= 0.5:
                    confirmed += 1
            if confirmed:
                result["filter_reason"] += "; confermato nelle sezioni adiacenti"
                result["false_positive_suspect"] = False
            continue
        neighbors = []
        for j in (i - 1, i + 1):
            if 0 <= j < len(results):
                other = results[j].get("vehicle")
                if other and np.isfinite(other[0]):
                    same_x = (np.isfinite(vehicle[2]) and np.isfinite(other[2]) and
                              abs(other[2] - vehicle[2]) <= 0.50)
                    same_h = abs(other[0] - vehicle[0]) <= tol_h
                    same_z = (not np.isfinite(vehicle[3]) or not np.isfinite(other[3]) or
                              abs(other[3] - vehicle[3]) <= 0.40)
                    if same_x and same_h and same_z:
                        neighbors.append(j)
        if not neighbors and result.get("obstacle_class") == "POSSIBILE VEICOLO":
            result["filter_reason"] += "; assenza di continuità geometrica nelle sezioni adiacenti"
        elif neighbors and result.get("obstacle_class") == "OSTACOLO DA VERIFICARE":
            result["obstacle_class"] = "OSTACOLO PERSISTENTE"
            result["filter_reason"] = "Continuità di X, altezza e quota nelle sezioni adiacenti"
            result["false_positive_suspect"] = False


def _forward_run_extent(h, tol):
    """Per ogni i, ultimo indice R >= i tale che tutti i valori in (i, R] siano finiti e
    |h_j - h_i| <= tol. Ricerca binaria su tabelle sparse di max/min: O(n log n)."""
    n = len(h)
    finite = np.isfinite(h)
    table_max = [np.where(finite, h, np.inf)]
    table_min = [np.where(finite, h, -np.inf)]
    level = 1
    while (1 << level) <= n:
        half = 1 << (level - 1)
        table_max.append(np.maximum(table_max[-1][:-half], table_max[-1][half:]))
        table_min.append(np.minimum(table_min[-1][:-half], table_min[-1][half:]))
        level += 1
    current = np.where(finite, h, np.nan)
    pos = np.arange(n)
    for level in range(len(table_max) - 1, -1, -1):
        step = 1 << level
        start = pos + 1
        ok = start <= n - step
        safe = np.where(ok, start, 0)
        with np.errstate(invalid='ignore'):
            extend = ok & ((table_max[level][safe] - current) <= tol) & ((current - table_min[level][safe]) <= tol)
        pos = np.where(extend, pos + step, pos)
    return pos


def apply_longitudinal_persistence(results, p):
    """Marca come OSTACOLO ISOLATO le altezze finite senza almeno 'persistenza' sezioni
    consecutive entro la tolleranza. Stessa regola della v20, in O(n log n)."""
    required = int(p["persistence"])
    if required <= 1:
        return
    n = len(results)
    h = np.full(n, np.nan)
    for i, result in enumerate(results):
        vehicle = result.get("vehicle")
        if vehicle and np.isfinite(vehicle[0]):
            h[i] = float(vehicle[0])
    finite = np.isfinite(h)
    if not finite.any():
        return
    tol = float(p["persistence_tolerance"])
    right = _forward_run_extent(h, tol)
    left = (n - 1 - _forward_run_extent(h[::-1], tol))[::-1]
    good = finite & ((right - left + 1) >= required)
    diff = np.zeros(n + 1, dtype=np.int64)
    np.add.at(diff, left[good], 1)
    np.add.at(diff, right[good] + 1, -1)
    covered = np.cumsum(diff[:-1]) > 0
    for i in np.flatnonzero(finite & ~covered):
        results[i]["persistent"] = False
        results[i]["status"] = "OSTACOLO ISOLATO"


def _clearance_task(args):
    index, path, params = args
    try:
        return index, analyze_section_file(path, params)
    except Exception as exc:
        return index, {"file": os.path.basename(path), "vehicle": None,
                       "status": "ERRORE: " + str(exc), "persistent": False}


def _drain_futures(pool, tasks, results, progress, cancel, inflight, state):
    pending = set()
    iterator = iter(tasks)
    exhausted = False
    while True:
        while not exhausted and len(pending) < inflight and not (cancel is not None and cancel.is_set()):
            try:
                pending.add(pool.submit(_clearance_task, next(iterator)))
            except StopIteration:
                exhausted = True
        if not pending:
            break
        done, pending = wait(pending, timeout=0.25, return_when=FIRST_COMPLETED)
        for future in done:
            index, result = future.result()
            results[index] = result
            state['done'] += 1
            if progress:
                progress(state['done'], state['total'])
        if cancel is not None and cancel.is_set():
            for future in pending:
                future.cancel()
            raise TaskCancelled()


def run_clearance_batch(files, params, progress=None, cancel=None, workers=None, use_processes=True):
    """Analizza tutte le sezioni DXF. Con molti file usa un pool di processi (tutti i core);
    se il pool non e disponibile ripiega automaticamente sui thread."""
    total = len(files)
    results = [None] * total
    workers = workers or default_workers(8)
    tasks = [(i, path, params) for i, path in enumerate(files)]
    state = {'done': 0, 'total': total}
    mode = "thread"
    if use_processes and total >= 12 and workers > 1:
        try:
            context = multiprocessing.get_context("spawn")
            with ProcessPoolExecutor(max_workers=workers, mp_context=context) as pool:
                _drain_futures(pool, tasks, results, progress, cancel, workers * 3, state)
            mode = f"{workers} processi"
        except TaskCancelled:
            raise
        except Exception as exc:
            LOGGER.warning("Pool di processi non disponibile (%s): ripiego sui thread", exc)
    remaining = [task for task in tasks if results[task[0]] is None]
    if remaining:
        with ThreadPoolExecutor(max_workers=min(workers, 6)) as pool:
            _drain_futures(pool, remaining, results, progress, cancel, min(workers, 6) * 3, state)
        if mode == "thread":
            mode = f"{min(workers, 6)} thread"
    return results, mode


HEIGHT_FILTERS = ["Tutte", "< 4.00 m", "4.00 - 4.50 m", "4.50 - 5.00 m", "5.00 - 5.50 m", ">= 5.50 m", "LIBERA"]
HEIGHT_TAG_COLORS = {"h_crit": "#f8d7da", "h_warn": "#ffe0b2", "h_check": "#fff3b0",
                     "h_ok": "#dcf2dc", "h_wide": "#dceefb", "free": "#eef7ee", "error": "#e6e6e6"}


def height_class_tag(h, status=""):
    if str(status).upper().startswith("ERRORE"):
        return "error"
    if h is None or (isinstance(h, float) and np.isnan(h)):
        return ""
    if np.isinf(h):
        return "free"
    if h < 4.0:
        return "h_crit"
    if h < 4.5:
        return "h_warn"
    if h < 5.0:
        return "h_check"
    if h < 5.5:
        return "h_ok"
    return "h_wide"


def kml_color_for_height(height):
    """Colore KML (aabbggrr) a gradiente rosso -> arancio -> giallo -> verde -> azzurro."""
    if not np.isfinite(height):
        return "ff00aa00"
    h = float(np.clip(height, 3.5, 6.0))
    stops = [(3.5, (255, 0, 0)), (4.5, (255, 165, 0)), (5.0, (255, 255, 0)),
             (5.5, (0, 192, 0)), (6.0, (0, 160, 255))]
    for (h0, c0), (h1, c1) in zip(stops[:-1], stops[1:]):
        if h <= h1:
            t = (h - h0) / (h1 - h0)
            r = round(c0[0] + (c1[0] - c0[0]) * t)
            g = round(c0[1] + (c1[1] - c0[1]) * t)
            b = round(c0[2] + (c1[2] - c0[2]) * t)
            return f"ff{b:02x}{g:02x}{r:02x}"
    return "ffffa000"


# Colonne del riepilogo altezze libere: un'unica definizione per CSV, KML e ricaricamento.
# (colonna CSV, etichetta leggibile, chiave nel risultato, tipo)
CLEARANCE_COLUMNS = [
    ("nome_strada", "Strada", "route:nome_strada", "text"),
    ("km_iniziale", "Km iniziale", "route:km_iniziale", "text"),
    ("km_finale", "Km finale", "route:km_finale", "text"),
    ("progressivo_sezione", "N. progressivo", "row", "int"),
    ("file", "File DXF", "file", "text"),
    ("indice_profilo", "Profilo", "profile_number", "int"),
    ("progressiva_m", "Progressiva [m]", "chainage", "f2"),
    ("coordinata_x_asse", "X asse", "map_x", "f3"),
    ("coordinata_y_asse", "Y asse", "map_y", "f3"),
    ("quota_z_asse", "Quota asse [m]", "map_z", "f3"),
    ("longitudine_wgs84", "Longitudine asse (WGS84)", "longitude_wgs84", "f8"),
    ("latitudine_wgs84", "Latitudine asse (WGS84)", "latitude_wgs84", "f8"),
    ("crs_asse", "Sistema di riferimento", "crs_text", "text"),
    ("azimut_asse_gradi", "Azimut asse [°]", "azimuth_deg", "f2"),
    ("x_inizio_sezione", "X inizio sezione", "section_start_x", "f3"),
    ("y_inizio_sezione", "Y inizio sezione", "section_start_y", "f3"),
    ("x_fine_sezione", "X fine sezione", "section_end_x", "f3"),
    ("y_fine_sezione", "Y fine sezione", "section_end_y", "f3"),
    ("fonte_coordinate", "Fonte delle coordinate", "coord_source", "text"),
    ("calcolo_corridoio_attivo", "Corridoio mezzo attivo", "vehicle_enabled", "bool"),
    ("modalita_calcolo_altezza", "Modalità di calcolo", "calculation_mode", "text"),
    ("bordo_bitume_sx_m", "Bordo bitume SX [m]", "road_left", "f2"),
    ("bordo_bitume_dx_m", "Bordo bitume DX [m]", "road_right", "f2"),
    ("larghezza_bitume_m", "Larghezza bitume [m]", "road_width", "f2"),
    ("larghezza_corridoio_m", "Larghezza corridoio [m]", "corridor_width", "f2"),
    ("altezza_transitabile_m", "Altezza libera critica [m]", "vehicle:0", "height"),
    ("esito_transito", "Esito transito del mezzo", "verdict", "text"),
    ("margine_altezza_m", "Margine sull'altezza [m]", "height_margin", "f3"),
    ("offset_centro_mezzo_m", "Offset centro mezzo [m]", "vehicle:1", "f2"),
    ("x_ostacolo_critico_m", "Ascissa ostacolo critico [m]", "vehicle:2", "f2"),
    ("quota_ostacolo_critico_m", "Quota ostacolo critico [m]", "vehicle:3", "f3"),
    ("quota_piano_ostacolo_m", "Quota piano sotto l'ostacolo [m]", "road_z_critical", "f3"),
    ("x_ostacolo_critico_mappa", "X ostacolo critico", "critical_map_x", "f3"),
    ("y_ostacolo_critico_mappa", "Y ostacolo critico", "critical_map_y", "f3"),
    ("lon_ostacolo_critico", "Longitudine ostacolo critico (WGS84)", "critical_lon", "f8"),
    ("lat_ostacolo_critico", "Latitudine ostacolo critico (WGS84)", "critical_lat", "f8"),
    ("rmse_piano_stradale_m", "RMSE piano stradale [m]", "rmse", "f3"),
    ("ostacolo_persistente", "Ostacolo persistente", "persistent", "bool"),
    ("classe_ostacolo", "Classe ostacolo", "obstacle_class", "text"),
    ("sospetto_falso_positivo", "Sospetto falso positivo", "false_positive_suspect", "bool"),
    ("motivo_classificazione", "Motivo della classificazione", "filter_reason", "text"),
    ("collegato_al_piano", "Collegato al piano stradale", "ground_connected", "bool"),
    ("larghezza_oggetto_stimata_m", "Larghezza oggetto stimata [m]", "estimated_object_width", "f2"),
    ("stato", "Stato", "status", "text"),
    ("larghezza_sezione_m", "Larghezza sezione [m]", "section_width", "f2"),
    ("spessore_sezione_m", "Spessore sezione [m]", "section_thickness", "f2"),
    ("punti_sezione", "Punti nella sezione", "section_points", "int"),
    ("data_estrazione", "Data estrazione", "extraction_date", "text"),
    ("altezza_mezzo_m", "Altezza del mezzo [m]", "required_height", "f2"),
    ("franco_verticale_m", "Franco verticale [m]", "vertical_margin", "f2"),
    ("altezza_senza_filtri_m", "Altezza senza filtri [m]", "height_unfiltered", "f3"),
    ("oggetti_esclusi", "Oggetti esclusi", "excluded_summary", "text"),
    ("bordo_sx_motivo", "Bordo SX del piano", "stop_left", "text"),
    ("bordo_dx_motivo", "Bordo DX del piano", "stop_right", "text"),
    ("metodo_piano", "Metodo del piano viabile", "road_method", "text"),
    ("intensita_usata", "Intensità usata", "intensity_used", "bool"),
]
HEIGHT_BAND_LABELS = {"h_crit": "< 4,00 m", "h_warn": "4,00 - 4,50 m", "h_check": "4,50 - 5,00 m",
                      "h_ok": "5,00 - 5,50 m", "h_wide": ">= 5,50 m", "free": "libera"}


def clearance_value(result, key, kind, ctx):
    """Valore grezzo di una colonna del riepilogo per un risultato."""
    if key.startswith("route:"):  # dati della strada della GUI, altrimenti quelli scritti nel DXF
        return ctx.get("route", {}).get(key[6:]) or (result.get("section_route") or {}).get(key[6:], "")
    if key == "row":
        return ctx.get("row", np.nan)
    if key == "profile_number":
        index = result.get("profile_index")
        try:
            return int(index) + 1 if index is not None and np.isfinite(index) else ctx.get("row", np.nan)
        except TypeError:
            return ctx.get("row", np.nan)
    if key.startswith("vehicle:"):
        vehicle = result.get("vehicle")
        if not vehicle:
            return np.nan
        value = vehicle[int(key[8:])]
        return value if (key != "vehicle:0" or np.isfinite(value)) else np.nan  # LIBERA: cella vuota
    if key == "height_unfiltered":
        value = result.get(key, np.nan)
        return float(value) if value is not None and np.isfinite(value) else np.nan
    if key == "road_z_critical":
        vehicle = result.get("vehicle")
        if vehicle and np.isfinite(vehicle[0]) and np.isfinite(vehicle[3]):
            return float(vehicle[3] - vehicle[0])
        return np.nan
    if key == "crs_text":
        return result.get("crs_text") or ctx.get("crs_text", "")
    if key == "obstacle_class":
        return result.get(key, "NON CLASSIFICATO")
    default = {"text": "", "bool": False}.get(kind, np.nan)
    value = result.get(key, default)
    return default if value is None else value


def clearance_csv_rows(results, ctx):
    rows = []
    for row, result in enumerate(results, start=1):
        local = dict(ctx, row=row)
        rows.append({column: clearance_value(result, key, kind, local) for column, _label, key, kind in CLEARANCE_COLUMNS})
    return rows


def _format_value(value, kind, result=None):
    """Testo leggibile di un valore; stringa vuota se il dato non e presente."""
    if kind == "height":
        vehicle = (result or {}).get("vehicle")
        if vehicle and not np.isfinite(vehicle[0]):
            return "LIBERA"
    if value is None:
        return ""
    if kind == "bool":
        if isinstance(value, float) and np.isnan(value):
            return ""
        return "sì" if bool(value) else "no"
    if kind == "text":
        text = str(value).strip()
        return "" if text.lower() in ("nan", "none") else text
    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    if not np.isfinite(number):
        return ""
    if kind == "int":
        return str(int(round(number)))
    decimals = {"f2": 2, "f3": 3, "f4": 4, "f8": 8, "height": 3}.get(kind, 3)
    return f"{number:.{decimals}f}"


def clearance_metadata(result, ctx):
    """Metadati presenti per una sezione: lista di (colonna, etichetta, testo) non vuoti."""
    items = []
    for column, label, key, kind in CLEARANCE_COLUMNS:
        text = _format_value(clearance_value(result, key, kind, ctx), kind, result)
        if text != "":
            items.append((column, label, text))
        if column == "altezza_transitabile_m":
            vehicle = result.get("vehicle")
            h = float(vehicle[0]) if vehicle else np.nan
            band = HEIGHT_BAND_LABELS.get(height_class_tag(h, result.get("status", "")), "")
            if band:
                items.append(("fascia_altezza", "Fascia di altezza", band))
    return items


def _html_table(items):
    rows = "".join(f'<tr><td style="padding:2px 8px 2px 0"><b>{escape(label)}</b></td>'
                   f'<td style="padding:2px 0">{escape(text)}</td></tr>' for label, text in items)
    return f'<table style="font-family:Arial,sans-serif;font-size:12px;border-collapse:collapse">{rows}</table>'


def _extended_data(items):
    data = "".join(f'<Data name={quoteattr(column)}><displayName>{escape(label)}</displayName>'
                   f'<value>{escape(text)}</value></Data>' for column, label, text in items)
    return f'<ExtendedData>{data}</ExtendedData>'


def build_clearance_kml(nodes, title, ctx=None, document_items=None):
    """KML del tracciato a gradiente di altezza e dei nodi critici.

    nodes: lista ordinata di dict con 'result', 'row', 'height', 'lon', 'lat', 'x', 'y',
    'crit_lon', 'crit_lat'. Ogni nodo critico riporta altezza critica, classe e tutti i
    metadati presenti, sia in tabella (fumetto) sia come ExtendedData (attributi GIS).
    I sottotratti consecutivi con lo stesso colore vengono uniti in un'unica linea."""
    ctx = ctx or {}
    runs = []  # [style_key, coords, primo risultato, ultimo risultato, hmin, hmax]
    styles = {}
    for interval in range(len(nodes) - 1):
        a, b = nodes[interval], nodes[interval + 1]
        h1, h2 = a['height'], b['height']
        if all(np.isfinite(v) for v in (a['x'], a['y'], b['x'], b['y'])):
            distance = float(np.hypot(b['x'] - a['x'], b['y'] - a['y']))
        else:
            distance = 10.0
        parts = max(2, min(100, int(np.ceil(distance))))
        for part in range(parts):
            t0, t1 = part / parts, (part + 1) / parts
            tm = (t0 + t1) * 0.5
            if np.isfinite(h1) and np.isfinite(h2):
                hm = h1 + (h2 - h1) * tm
            elif np.isfinite(h1):
                hm = h1
            elif np.isfinite(h2):
                hm = h2
            else:
                hm = np.inf
            q = round(hm, 1) if np.isfinite(hm) else np.inf
            key = 'free' if not np.isfinite(q) else ('h' + f'{q:.1f}'.replace('.', '_').replace('-', 'm'))
            styles[key] = kml_color_for_height(q)
            p0 = (a['lon'] + (b['lon'] - a['lon']) * t0, a['lat'] + (b['lat'] - a['lat']) * t0)
            p1 = (a['lon'] + (b['lon'] - a['lon']) * t1, a['lat'] + (b['lat'] - a['lat']) * t1)
            if runs and runs[-1][0] == key:
                run = runs[-1]
                run[1].append(p1)
                run[3] = b['result']
                if np.isfinite(hm):
                    run[4], run[5] = min(run[4], hm), max(run[5], hm)
            else:
                runs.append([key, [p0, p1], a['result'], b['result'],
                             hm if np.isfinite(hm) else np.inf, hm if np.isfinite(hm) else -np.inf])
    lines = ['<?xml version="1.0" encoding="UTF-8"?>',
             '<kml xmlns="http://www.opengis.net/kml/2.2"><Document>',
             f'<name>{escape(title)}</name>']
    if document_items:
        lines.append(f'<description><![CDATA[{_html_table(document_items)}]]></description>')
        lines.append(_extended_data([(f"documento_{i}", label, text) for i, (label, text)
                                     in enumerate(document_items, start=1)]))
    for key, color in sorted(styles.items()):
        lines.append(f'<Style id="{key}"><LineStyle><color>{color}</color><width>6</width></LineStyle></Style>')
    for tag, color in (("pt_crit", "ff0000ff"), ("pt_warn", "ff0080ff"), ("pt_check", "ff00ffff"),
                       ("pt_ok", "ff00c000"), ("pt_wide", "ffff8000")):
        lines.append(f'<Style id="{tag}"><IconStyle><color>{color}</color><scale>1.1</scale><Icon>'
                     '<href>http://maps.google.com/mapfiles/kml/shapes/placemark_circle.png</href>'
                     '</Icon></IconStyle><LabelStyle><scale>0.8</scale></LabelStyle></Style>')
    lines.append('<Folder><name>Tracciato altezze libere</name>')
    for number, (key, coords, first, last, hmin, hmax) in enumerate(runs, start=1):
        if np.isfinite(hmin) and np.isfinite(hmax):
            heights = f'{hmin:.2f} m' if abs(hmax - hmin) < 0.005 else f'da {hmin:.2f} a {hmax:.2f} m'
        else:
            heights = 'LIBERA'
        items = [("Da", str(first.get("file", ""))), ("A", str(last.get("file", ""))),
                 ("Altezza interpolata", heights),
                 ("Classe iniziale", str(first.get("obstacle_class", ""))),
                 ("Classe finale", str(last.get("obstacle_class", "")))]
        coord_text = ' '.join(f'{lon:.9f},{lat:.9f},0' for lon, lat in coords)
        lines.extend([f'<Placemark><name>Tratto {number}</name><styleUrl>#{key}</styleUrl>',
                      f'<description><![CDATA[{_html_table(items)}]]></description>',
                      '<LineString><tessellate>1</tessellate><altitudeMode>clampToGround</altitudeMode>',
                      f'<coordinates>{coord_text}</coordinates>', '</LineString></Placemark>'])
    lines.append('</Folder><Folder><name>Nodi critici</name>')
    for node in nodes:
        h = node['height']
        if not np.isfinite(h):
            continue
        result = node['result']
        tag = {"h_crit": "pt_crit", "h_warn": "pt_warn", "h_check": "pt_check",
               "h_ok": "pt_ok", "h_wide": "pt_wide"}.get(height_class_tag(h), "pt_wide")
        verdict = str(result.get("verdict", "") or "")
        if verdict:
            tag = "pt_ok" if verdict.startswith(VERDICT_PASS) else ("pt_warn" if verdict.startswith(VERDICT_LIMIT) else "pt_crit")
        lon = node['crit_lon'] if np.isfinite(node.get('crit_lon', np.nan)) else node['lon']
        lat = node['crit_lat'] if np.isfinite(node.get('crit_lat', np.nan)) else node['lat']
        items = clearance_metadata(result, dict(ctx, row=node.get('row', np.nan)))
        summary = [f"H libera {h:.3f} m", str(result.get("obstacle_class", ""))]
        if verdict:
            margin = result.get("height_margin", np.nan)
            summary.insert(1, verdict + (f" ({margin:+.2f} m)" if margin is not None and np.isfinite(margin) else ""))
        chainage = result.get("chainage", np.nan)
        if np.isfinite(chainage):
            summary.insert(1, f"progr. {chainage:.2f} m")
        header = (f'<p style="font-family:Arial,sans-serif;font-size:14px;margin:0 0 6px 0">'
                  f'<b>Altezza libera critica: {h:.3f} m</b>'
                  + (f'<br/><b>Esito: {escape(verdict)}</b>' if verdict else '') +
                  f'<br/>Classe: {escape(str(result.get("obstacle_class", "")))}</p>')
        lines.extend([f'<Placemark><name>{h:.2f} m</name>',
                      f'<Snippet maxLines="1">{escape(" · ".join(summary))}</Snippet>',
                      f'<styleUrl>#{tag}</styleUrl>',
                      f'<description><![CDATA[{header}{_html_table([(l, t) for _c, l, t in items])}]]></description>',
                      _extended_data(items),
                      f'<Point><coordinates>{lon:.9f},{lat:.9f},0</coordinates></Point></Placemark>'])
    lines.append('</Folder></Document></kml>')
    return '\n'.join(lines), len(runs)


def draw_clearance_result(ax, r, opts):
    """Disegna una sezione: punti (anche per intensità), punti esclusi, piano viabile con i motivi
    dei bordi, corridoio e sagoma del mezzo, ostacolo critico (GUI ed export)."""
    x, z = r["points"][:, 0], r["points"][:, 1]
    ax.clear()
    excluded = r.get("excluded_mask")
    excluded = (np.asarray(excluded, dtype=bool) if excluded is not None and len(excluded) == len(x)
                else np.zeros(len(x), dtype=bool))
    normal = ~excluded
    big = len(x) > 20000
    if opts.get("show_raw", True):
        intensity = r.get("intensity")
        if opts.get("color_intensity") and intensity is not None and len(intensity) == len(x):
            low, high = robust_intensity_range(intensity)
            ax.scatter(x[normal], z[normal], s=1, c=np.asarray(intensity)[normal], cmap="viridis", vmin=low, vmax=high,
                       label="Punti sezione (intensità)", rasterized=big)
        else:
            ax.scatter(x[normal], z[normal], s=1, c="0.70", label="Punti sezione", rasterized=big)
        if excluded.any():
            ax.scatter(x[excluded], z[excluded], s=5, c="#d81b60", marker="x", linewidths=0.6, alpha=0.6,
                       label="Esclusi (veicoli / rumore)", rasterized=big)
    if opts.get("show_road", True):
        bridged = np.asarray(r.get("road_bridged", np.zeros(len(r["road_x"]), dtype=bool)), dtype=bool)
        ax.plot(r["road_x"], r["road_z"], color="green", lw=2.5, label="Piano viabile")
        if bridged.any():
            ax.scatter(r["road_x"][bridged], r["road_z"][bridged], s=22, c="orange", marker="s",
                       label="Piano ricostruito (vuoti, veicoli)")
    if opts.get("show_bounds", True):
        for xb, why in ((r["road_left"], r.get("stop_left")), (r["road_right"], r.get("stop_right"))):
            ax.axvline(xb, color="green", ls="--", lw=1)
            if why:
                zb = float(road_height(np.asarray([xb]), r["road_x"], r["road_z"])[0])
                ax.annotate(str(why), xy=(xb, zb), xytext=(0, 12), textcoords="offset points", rotation=90,
                            fontsize=7, color="darkgreen", ha="center", va="bottom")
    vehicle = r.get("vehicle")
    verdict = str(r.get("verdict", "") or "")
    if vehicle:
        h, center, critical_x, critical_z = vehicle
        half = r.get("corridor_width", np.nan) / 2.0
        if r.get("vehicle_enabled", True) and opts.get("show_vehicle", True) and np.isfinite(half):
            ax.axvspan(center - half, center + half, color="royalblue", alpha=0.10, label="Corridoio mezzo")
            ax.axvline(center, color="royalblue", lw=1, ls=":")
        required = r.get("required_height", np.nan)
        width = r.get("vehicle_width", np.nan)
        if (opts.get("show_vehicle", True) and r.get("vehicle_enabled", True) and required is not None
                and np.isfinite(required) and required > 0 and np.isfinite(width)):
            base = float(road_height(np.asarray([center]), r["road_x"], r["road_z"])[0])
            color = "#2e7d32" if verdict.startswith(VERDICT_PASS) else ("#ef6c00" if verdict.startswith(VERDICT_LIMIT) else "#c62828")
            ax.add_patch(Rectangle((center - width / 2.0, base), width, required, facecolor=color, alpha=0.15,
                                   edgecolor=color, lw=1.5, label=f"Sagoma mezzo h = {required:.2f} m"))
        if opts.get("show_critical", True) and np.isfinite(h) and np.isfinite(critical_x):
            base = road_height(np.asarray([critical_x]), r["road_x"], r["road_z"])[0]
            ax.plot([critical_x, critical_x], [base, critical_z], color="red", lw=3, label=f"H libera = {h:.3f} m")
            ax.scatter([critical_x], [critical_z], c="red", s=50)
    ax.set_xlim(opts.get("xmin", -8.0), opts.get("xmax", 12.0))
    if len(r.get("road_x", [])):
        reference_z = float(road_height(np.asarray([0.0]), r["road_x"], r["road_z"])[0])
    elif len(r["points"]):
        reference_z = float(np.nanmedian(r["points"][:, 1]))
    else:
        reference_z = 0.0
    offset = opts.get("y_offset", 10.0)
    ax.set_ylim(reference_z - offset, reference_z + offset)
    ax.set_aspect('equal', adjustable='box') if opts.get("metric") else ax.set_aspect('auto')
    title = f'{r["file"]} - {r["status"]}'
    if verdict:
        margin = r.get("height_margin", np.nan)
        title += f"   ·   {verdict}" + (f" ({margin:+.2f} m)" if margin is not None and np.isfinite(margin) else "")
    ax.set_title(title)
    ax.set_xlabel("Ascissa trasversale [m]")
    ax.set_ylabel("Quota [m]")
    ax.grid(True, alpha=0.3)
    handles, _ = ax.get_legend_handles_labels()
    if handles:
        ax.legend(loc="upper right", fontsize=8)


def render_clearance_graph(path, r, opts, dpi):
    fig = Figure(figsize=(12, 8))
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(111)
    draw_clearance_result(ax, r, opts)
    fig.tight_layout()
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    return path


# --- 2.6 Asse automatico dalla nuvola (LAS-only) ----------------------------------------
def smooth_axis(axis, window=5):
    """Smussa l'asse conservando le estremita."""
    axis = np.asarray(axis, dtype=float)
    if len(axis) < 5:
        return axis
    window = max(3, int(window) | 1)
    half = window // 2
    padded = np.pad(axis, ((half, half), (0, 0)), mode='edge')
    kernel = np.ones(window, dtype=float) / window
    smoothed = np.column_stack([np.convolve(padded[:, i], kernel, mode='valid') for i in range(axis.shape[1])])
    smoothed[0] = axis[0]
    smoothed[-1] = axis[-1]
    return smoothed


def resample_axis(axis, spacing):
    """Ricampiona una polilinea 3D a passo regolare."""
    axis = np.asarray(axis, dtype=float)
    lengths = np.linalg.norm(np.diff(axis[:, :2], axis=0), axis=1)
    cumulative = np.concatenate(([0.0], np.cumsum(lengths)))
    valid = np.concatenate(([True], np.diff(cumulative) > 1e-6))
    axis, cumulative = axis[valid], cumulative[valid]
    if len(axis) < 2 or cumulative[-1] <= 0:
        return axis
    distances = np.arange(0.0, cumulative[-1] + spacing * 0.5, spacing)
    distances[-1] = min(distances[-1], cumulative[-1])
    return np.column_stack([np.interp(distances, cumulative, axis[:, i]) for i in range(3)])


def axis_from_point_sample(sample, profile_interval=10.0):
    """Ricostruisce un asse curvilineo con uno skeleton a grafo sulla densita dei punti.
    Restituisce (asse Nx3, informazioni)."""
    if sample is None or len(sample) < 100:
        raise ValueError("Punti insufficienti per ricostruire automaticamente l'asse dal LAS.")
    sample = np.asarray(sample, dtype=float)[:, :3] if np.asarray(sample).shape[1] >= 3 else \
        np.column_stack((np.asarray(sample, dtype=float)[:, :2], np.zeros(len(sample))))
    sample = sample[np.isfinite(sample).all(axis=1)]
    if len(sample) < 100:
        raise ValueError("Il campione LAS non contiene abbastanza coordinate valide.")
    profile_interval = max(1.0, float(profile_interval))
    xy = sample[:, :2]
    q_low = np.percentile(xy, 0.5, axis=0)
    q_high = np.percentile(xy, 99.5, axis=0)
    span = np.maximum(q_high - q_low, 1.0)
    cloud_diag = float(np.hypot(span[0], span[1]))
    cell_size = float(np.clip(profile_interval * 0.5, 2.0, 8.0))
    cell_xy = np.floor((xy - q_low) / cell_size).astype(np.int64)
    valid_extent = np.all((xy >= q_low) & (xy <= q_high), axis=1)
    sample_work = sample[valid_extent]
    cell_xy = cell_xy[valid_extent]
    unique_cells, inverse, counts = np.unique(cell_xy, axis=0, return_inverse=True, return_counts=True)
    inverse = np.asarray(inverse).ravel()
    if len(unique_cells) < 8:
        raise ValueError("La point cloud non contiene una geometria sufficiente per definire un asse.")
    density_limit = max(2, int(np.percentile(counts, 15)))
    dense_ids = np.flatnonzero(counts >= density_limit)
    if len(dense_ids) < 8:
        dense_ids = np.arange(len(unique_cells))
    order = np.argsort(inverse, kind='stable')
    grouped = sample_work[order]
    starts = np.concatenate(([0], np.cumsum(counts)[:-1]))
    representatives, representative_cells = [], []
    for cid in dense_ids:
        pts = grouped[starts[cid]:starts[cid] + counts[cid]]
        if len(pts) == 0:
            continue
        representatives.append([np.median(pts[:, 0]), np.median(pts[:, 1]), np.percentile(pts[:, 2], 10)])
        representative_cells.append(unique_cells[cid])
    nodes = np.asarray(representatives, dtype=float)
    grid_cells = np.asarray(representative_cells, dtype=np.int64)
    if len(nodes) < 8:
        raise ValueError("Dopo il filtraggio densita restano troppo pochi punti per l'asse LAS.")
    lookup = {tuple(c): i for i, c in enumerate(grid_cells)}
    rows, cols, weights = [], [], []
    for i, cell in enumerate(grid_cells):
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                if dx == 0 and dy == 0:
                    continue
                j = lookup.get((int(cell[0] + dx), int(cell[1] + dy)))
                if j is not None and j > i:
                    distance = float(np.linalg.norm(nodes[i, :2] - nodes[j, :2]))
                    if 0 < distance <= cell_size * 2.2:
                        rows.extend((i, j))
                        cols.extend((j, i))
                        weights.extend((distance, distance))
    if not rows:
        raise ValueError("Impossibile costruire una continuita geometrica nella point cloud.")
    graph = coo_matrix((weights, (rows, cols)), shape=(len(nodes), len(nodes))).tocsr()
    _, labels = connected_components(graph, directed=False)
    main_label = int(np.argmax(np.bincount(labels)))
    component_idx = np.flatnonzero(labels == main_label)
    if len(component_idx) < 8:
        raise ValueError("La componente principale del LAS e troppo frammentata per ricavare l'asse.")
    subgraph = graph[component_idx][:, component_idx]
    subnodes = nodes[component_idx]
    center_local = int(np.argmin(np.linalg.norm(subnodes[:, :2] - np.median(subnodes[:, :2], axis=0), axis=1)))
    dist0 = dijkstra(subgraph, directed=False, indices=center_local)
    endpoint_a = int(np.nanargmax(np.where(np.isfinite(dist0), dist0, -1)))
    dist_a, predecessors = dijkstra(subgraph, directed=False, indices=endpoint_a, return_predecessors=True)
    endpoint_b = int(np.nanargmax(np.where(np.isfinite(dist_a), dist_a, -1)))
    path = [endpoint_b]
    current = endpoint_b
    while current != endpoint_a:
        current = int(predecessors[current])
        if current < 0:
            raise ValueError("Ricostruzione del percorso principale LAS non riuscita.")
        path.append(current)
        if len(path) > len(subnodes) + 1:
            raise ValueError("Percorso LAS non valido.")
    path.reverse()
    axis = subnodes[np.asarray(path, dtype=int)]
    axis = smooth_axis(axis, window=5)
    axis = resample_axis(axis, spacing=max(2.0, min(10.0, profile_interval * 0.5)))
    tree = cKDTree(xy)
    local_radius = max(cell_size * 1.5, profile_interval)
    refined = axis.copy()
    for i, node in enumerate(axis):
        idx = tree.query_ball_point(node[:2], r=local_radius)
        if len(idx) >= 10:
            refined[i, 2] = np.percentile(sample[np.asarray(idx, dtype=int)][:, 2], 10)
    axis = smooth_axis(refined, window=5)
    development = float(np.sum(np.linalg.norm(np.diff(axis[:, :2], axis=0), axis=1)))
    straight = float(np.linalg.norm(axis[-1, :2] - axis[0, :2]))
    if len(axis) < 5 or development < max(20.0, profile_interval * 2):
        raise ValueError("L'asse LAS ricostruito e troppo corto per generare profili affidabili.")
    if development > cloud_diag * 8:
        raise ValueError("L'asse LAS presenta un percorso anomalo; verificare rumore o ramificazioni nella nuvola.")
    info = {"nodes": len(axis), "development": development, "cell": cell_size,
            "sinuosity": development / straight if straight > 0 else 1.0}
    return axis, info


# =============================================================================
# 3. COMPONENTI GUI RIUTILIZZABILI
# =============================================================================
TOOLTIPS = {
    "interval": "Distanza tra due sezioni consecutive, misurata lungo la progressiva planimetrica dell'asse.",
    "width": "Lunghezza totale della sezione trasversale, centrata sull'asse (metà per lato).",
    "thickness": "Spessore della fetta di nuvola raccolta attorno a ogni sezione, nella direzione dell'asse.",
    "low_ram_mode": "La nuvola non viene caricata in memoria: ogni LAS/LAZ viene letto a blocchi una sola volta "
                    "durante l'estrazione. Indicata per nuvole molto grandi. Vale dal prossimo caricamento.",
    "color_by_intensity": "Colora i punti secondo l'intensità LAS con la mappa colori scelta in Output.",
    "show_pc_on_map": "Mostra sulla mappa un campione della nuvola (50.000 punti).",
    "generate_report": "Salva il report con origine, progressiva, azimut ed estremi di ogni sezione.",
    "intensity_mode": "Automatica: contrasto sul 2-98° percentile delle intensità della nuvola caricata.\n"
                      "Fissa: intervallo costante, utile per confrontare rilievi diversi.\n"
                      "La stessa scala è usata in anteprima e nelle immagini esportate.",
    "excluded_classes": "Classi LAS da ignorare, es. 7 (rumore basso) e 18 (rumore alto): «7, 18» oppure "
                        "intervalli «3-5». Vuoto = nessuna esclusione. Vale dal prossimo caricamento.",
    "road_name": "Nome della strada: prefisso dei report e titolo dei file KML.",
    "las_axis": "Ricostruisce l'asse dalla densità dei punti quando non è disponibile una traiettoria CSV.",
    "reproject": "Riproietta la nuvola di lavoro nel fuso UTM scelto; la traiettoria resta invariata.",
    "export_pc": "Esporta i LAS: copia se non riproiettati, altrimenti trasformati nel fuso scelto.",
    "preview_point_size": "Dimensione dei punti nel grafico di anteprima.",
    "preview_axes": "Mostra assi metrici, griglia e asse centrale nel grafico di anteprima.",
    "output_point_size": "Dimensione dei punti nelle immagini esportate.",
    "image_title": "Aggiunge un titolo con numero di profilo, progressiva e numero di punti.",
    "image_axes": "Aggiunge assi metrici, griglia e asse centrale alle immagini esportate.",
    "range": "Profili da esportare (estremi inclusi). Vuoto = tutti; un solo estremo = da lì alla fine o "
             "dall'inizio fino a lì.",
    "plan_dxf": "DXF in coordinate reali con asse, tracce delle sezioni e numeri: da sovrapporre alla cartografia.",
    "cl_xmin": "Limite sinistro della ricerca del piano stradale (m, negativo a sinistra dell'asse).",
    "cl_xmax": "Limite destro della ricerca del piano stradale (m).",
    "cl_seed_halfwidth": "Semilarghezza attorno all'asse usata per inizializzare il piano bitumato.",
    "cl_cell_width": "Larghezza delle celle trasversali per stimare la superficie stradale.",
    "cl_percentile": "Percentile delle quote di ogni cella usato come superficie (valori bassi = più vicino al suolo).",
    "cl_tolerance": "Tolleranza sui residui del fit RANSAC del piano stradale.",
    "cl_max_step": "Massimo salto di quota tra celle adiacenti per restare sul bitume.",
    "cl_max_slope": "Massima pendenza locale tra celle adiacenti (0,20 = 20%).",
    "cl_model_tolerance": "Scostamento massimo dal piano stimato per considerare una cella compatibile.",
    "cl_gap_cells": "Celle non compatibili consecutive tollerate prima di fermare l'espansione del bitume.",
    "cl_vehicle_width": "Larghezza del mezzo pesante di riferimento.",
    "cl_lateral_margin": "Franco laterale aggiunto su ciascun lato del mezzo.",
    "cl_center_step": "Passo con cui il corridoio del mezzo viene traslato per trovare la posizione migliore.",
    "cl_hmin": "Altezza minima sopra il piano da cui cercare ostacoli.",
    "cl_hmax": "Altezza massima sopra il piano entro cui cercare ostacoli.",
    "cl_obstacle_bin": "Larghezza delle celle del profilo degli ostacoli.",
    "cl_min_points": "Punti minimi in una cella per considerarla un ostacolo.",
    "cl_persistence": "Sezioni consecutive con altezza simile richieste per confermare un ostacolo (1 = disattivato).",
    "cl_persistence_tolerance": "Differenza di altezza ammessa tra sezioni consecutive per la persistenza.",
    "cl_bridge_max_gap": "Ampiezza massima di una lacuna del bitume da ricostruire.",
    "cl_bridge_max_dz": "Dislivello massimo tra i due bordi di una lacuna ricostruibile.",
    "cl_detection_mode": "Geometria + intensità (consigliato): il piano viabile si ferma a cordoli, gradini, barriere, "
                         "erba/ghiaia e, se presente, al cambio di materiale indicato dall'intensità; attraversa "
                         "segnaletica e veicoli. Automatico da traiettoria: metodo della v22.",
    "cl_use_intensity": "Usa l'intensità delle sezioni LAS o CSV per riconoscere l'asfalto (i DXF non la contengono).",
    "cl_stop_at_edge_line": "Limita la carreggiata alla linea di margine (esclude la banchina oltre la striscia).",
    "cl_curb_step": "Dislivello che interrompe il piano (cordoli, marciapiedi, scarpate).",
    "cl_roughness_max": "Irregolarità massima del suolo ammessa nel piano (erba e ghiaia sono più irregolari).",
    "cl_max_empty_gap": "Tratto senza punti attraversato senza altre verifiche.",
    "cl_max_occlusion": "Larghezza massima di un veicolo o di una zona d'ombra attraversata se il piano riprende oltre.",
    "cl_marking_max": "Larghezza massima di una fascia chiara considerata segnaletica (oltre: materiale diverso).",
    "cl_intensity_k": "Tolleranza sull'intensità dell'asfalto, in multipli della variabilità misurata vicino all'asse.",
    "cl_barrier_max_height": "Un oggetto a terra più basso di così è una barriera (ferma il piano); più alto è un veicolo.",
    "cl_cluster_radius": "Distanza massima tra punti dello stesso oggetto.",
    "cl_cluster_min_points": "Oggetti più piccoli di così (e compatti) sono rumore e vengono esclusi.",
    "cl_exclude_grounded": "Gli oggetti appoggiati sulla carreggiata non più alti né larghi di un veicolo sono traffico: "
                           "non limitano l'altezza.",
    "cl_vehicle_max_height": "Un oggetto appoggiato più alto di così non viene escluso come veicolo.",
    "cl_vehicle_max_width": "Un oggetto appoggiato più largo di così non viene escluso come veicolo.",
    "cl_required_height": "Altezza del mezzo da verificare: con 0 l'esito non viene calcolato.",
    "cl_vertical_margin": "Franco di sicurezza sopra il mezzo: con margine inferiore l'esito è «AL LIMITE».",
    "also_las": "Salva anche ogni sezione in LAS con intensità e georeferenziazione: è il formato consigliato per il "
                "calcolo delle altezze libere.",
}


class Tooltip:
    """Suggerimento che compare dopo una breve sosta del puntatore."""

    def __init__(self, widget, text, delay=650):
        self.widget, self.text, self.delay = widget, text, delay
        self._after = None
        self._tip = None
        widget.bind("<Enter>", self._schedule, add="+")
        widget.bind("<Leave>", self._hide, add="+")
        widget.bind("<ButtonPress>", self._hide, add="+")

    def _schedule(self, _event=None):
        self._cancel()
        self._after = self.widget.after(self.delay, self._show)

    def _cancel(self):
        if self._after is not None:
            try:
                self.widget.after_cancel(self._after)
            except Exception:
                pass
            self._after = None

    def _show(self):
        if self._tip is not None or not self.text:
            return
        try:
            x = self.widget.winfo_rootx() + 18
            y = self.widget.winfo_rooty() + self.widget.winfo_height() + 4
        except tk.TclError:
            return
        tip = tk.Toplevel(self.widget)
        tip.wm_overrideredirect(True)
        tip.wm_geometry(f"+{x}+{y}")
        tk.Label(tip, text=self.text, justify="left", background="#fffbe6", foreground="#222222",
                 relief="solid", borderwidth=1, wraplength=380, padx=7, pady=5,
                 font=("Segoe UI", 9)).pack()
        self._tip = tip

    def _hide(self, _event=None):
        self._cancel()
        if self._tip is not None:
            self._tip.destroy()
            self._tip = None


class ScrollableFrame(ttk.Frame if ttk is not None else object):
    """Pannello verticale scorrevole (rotella del mouse gestita dall'applicazione)."""

    def __init__(self, parent, width=440, **kwargs):
        super().__init__(parent, **kwargs)
        self.canvas = tk.Canvas(self, width=width, highlightthickness=0, borderwidth=0)
        self.vbar = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        self.inner = ttk.Frame(self.canvas, padding=(8, 8, 12, 8))
        self._window = self.canvas.create_window((0, 0), window=self.inner, anchor="nw")
        self.canvas.configure(yscrollcommand=self.vbar.set)
        self.canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.vbar.pack(side=tk.RIGHT, fill=tk.Y)
        self.inner.bind("<Configure>", lambda e: self.canvas.configure(scrollregion=self.canvas.bbox("all")))
        self.canvas.bind("<Configure>", lambda e: self.canvas.itemconfigure(self._window, width=e.width))

    def scroll(self, steps):
        first, last = self.canvas.yview()
        if first <= 0.0 and last >= 1.0:
            return
        self.canvas.yview_scroll(steps, "units")


# =============================================================================
# 4. APPLICAZIONE
# =============================================================================
class ProfileExtractorApp:
    """Interfaccia grafica: estrazione delle sezioni e calcolo delle altezze libere."""

    EXPORT_TYPES = ['Immagine', 'Dati Geometrici (DXF)', 'Dati Geometrici (LAS)', 'Dati Geometrici (CSV)']
    INTENSITY_MODES = ['Automatica (2-98%)', 'Fissa 0-100', 'Fissa 0-255', 'Fissa 0-65535']
    UTM_CHOICES = ['UTM 32N - EPSG:32632', 'UTM 33N - EPSG:32633', 'UTM 34N - EPSG:32634']
    COLORMAPS = ['viridis', 'plasma', 'inferno', 'magma', 'cividis', 'turbo', 'gray']
    TEXT_INPUT_CLASSES = ('TEntry', 'Entry', 'TSpinbox', 'Spinbox', 'TCombobox', 'Text', 'Treeview', 'Listbox')

    def __init__(self, root):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        self._FigureCanvasTkAgg = FigureCanvasTkAgg
        self._NavigationToolbar2Tk = NavigationToolbar2Tk
        self.root = root
        self.root.title(f"{APP_NAME} - v{APP_VERSION}")
        self.root.geometry("1600x950")
        self.root.minsize(1100, 680)
        self._init_state()
        self._init_variables()
        self._init_style()
        self._build_menu()
        self._build_layout()
        migrated = False
        if not self._load_settings(SETTINGS_FILE, startup=True) and os.path.isfile(SETTINGS_FILE_V22):
            # prima apertura della v23: si riprendono le impostazioni della v22 con il nuovo metodo del piano
            migrated = self._load_settings(SETTINGS_FILE_V22, startup=True)
            if migrated:
                self.cl_detection_mode_var.set(ROAD_METHOD_NEW)
        self._bind_shortcuts()
        self._on_export_type_change()
        self._update_profile_nav()
        self._update_info_bar()
        self.root.protocol("WM_DELETE_WINDOW", self._on_closing)
        self.root.after(30, self._drain_ui_queue)
        self._log(f"{APP_NAME} v{APP_VERSION} pronto. Decompressore LAZ: {laz_backend_label()}; "
                  f"CPU disponibili: {os.cpu_count() or 1}.")
        if migrated:
            self._log("Impostazioni importate dalla v22; il piano viabile usa ora il metodo «Geometria + intensità».")

    # ------------------------------------------------------------------ stato
    def _init_state(self):
        self._ui_queue = queue.Queue()
        self._closing = False
        self._busy = False
        self._task_name = ""
        self._cancel = threading.Event()
        self._last_progress_post = 0.0
        self._lockable = []
        self._image_only_widgets = []
        self._field_specs = {}
        self._settings_vars = {}
        self._defaults = {}
        self._allowed_values = {}
        self._scroll_panels = []
        self._last_dirs = {}
        self._cache_lock = threading.Lock()
        self._preview_lock = threading.Lock()
        self._preview_pending = None
        self._preview_running = False
        self._profiles_generation = 0
        self._tree_sort = (None, False)
        self._selected_annotation = None
        # Dati
        self.trajectory_data = None
        self.trajectory_crs = None
        self.point_cloud_crs = None
        self._las_crs_by_path = {}
        self._las_transformers = {}
        self.point_cloud_bounds = None
        self.crs_geometry_compatible = None
        self.trajectory_source = None  # 'CSV' oppure 'LAS_ONLY'
        self.profiles = []
        self.profile_collection = None
        self.selected_profile_index = None
        self.pc_overview_data = None
        self.intensity_auto_range = None
        self.point_cloud = None
        self.kdtree = None
        self.las_files_indexed = []
        self.point_cloud_source_files = []
        self.loaded_low_ram = False
        self.loaded_excluded_classes = frozenset()
        self.export_point_cloud_crs = None
        self.export_point_cloud_target_epsg = None
        self.low_ram_chunk_size = 1_000_000
        self.ram_profile_batch_size = 50
        # Altezze libere
        self._clearance_dxf_cache = OrderedDict()
        self.clearance_results = []
        self.clearance_filtered_indices = []
        self.clearance_report_mode = False
        self.clearance_report_crs = None

    def _var(self, name, default, kind='str', persist=True, values=None):
        var = (tk.BooleanVar if kind == 'bool' else tk.StringVar)(value=default)
        self._defaults[name] = default
        if persist:
            self._settings_vars[name] = var
        if values is not None:
            self._allowed_values[name] = list(values)
        return var

    def _init_variables(self):
        V = self._var
        # Estrazione
        self.low_ram_mode = V('low_ram_mode', False, 'bool')
        self.color_by_intensity = V('color_by_intensity', False, 'bool')
        self.show_pc_on_map = V('show_pc_on_map', False, 'bool')
        self.generate_report_var = V('generate_report', True, 'bool')
        self.intensity_mode_var = V('intensity_mode', self.INTENSITY_MODES[0], values=self.INTENSITY_MODES)
        self.excluded_classes_var = V('excluded_classes', '')
        self.road_name_var = V('road_name', '')
        self.km_start_var = V('km_start', '')
        self.km_end_var = V('km_end', '')
        self.traj_path_var = V('traj_path', '', persist=False)
        self.pc_path_var = V('pc_path', '', persist=False)
        self.out_dir_var = V('out_dir', '')
        self.reproject_utm_var = V('reproject_utm', self.UTM_CHOICES[0], values=self.UTM_CHOICES)
        self.reproject_progress_var = V('reproject_info', '', persist=False)
        self.interval_var = V('interval', '10.0')
        self.width_var = V('width', '20.0')
        self.thickness_var = V('thickness', '0.5')
        self.preview_point_size_var = V('preview_point_size', '0.1')
        self.preview_bg_color_var = V('preview_bg_color', 'white', values=['white', 'black', 'gray'])
        self.preview_point_color_var = V('preview_point_color', 'black', values=['black', 'blue', 'green', 'red'])
        self.preview_axes_var = V('preview_axes', False, 'bool')
        self.export_type_var = V('export_type', 'Immagine', values=self.EXPORT_TYPES)
        self.colormap_var = V('colormap', 'viridis', values=self.COLORMAPS)
        self.image_format_var = V('image_format', '.jpg', values=['.jpg', '.png', '.tif', '.pdf', '.svg'])
        self.report_format_var = V('report_format', '.txt', values=['.txt', '.csv'])
        self.report_delimiter_var = V('report_delimiter', ';', values=[';', ',', 'Tab'])
        self.output_point_size_var = V('output_point_size', '0.1')
        self.dpi_var = V('dpi', '150', values=['150', '300', '600'])
        self.output_bg_color_var = V('output_bg_color', 'white', values=['white', 'black', 'transparent'])
        self.output_point_color_var = V('output_point_color', 'black', values=['black', 'blue', 'green', 'red'])
        self.image_title_var = V('image_title', False, 'bool')
        self.image_axes_var = V('image_axes', False, 'bool')
        self.profile_range_start = V('range_start', '', persist=False)
        self.profile_range_end = V('range_end', '', persist=False)
        self.profile_nav_var = V('profile_nav', '', persist=False)
        self.profile_info_var = V('profile_info', 'Nessun profilo selezionato', persist=False)
        # Altezze libere
        self.cl_input_var = V('cl_input', '')
        self.cl_output_var = V('cl_output', '')
        self.cl_filter_status_var = V('cl_filter_status', 'Tutti', persist=False)
        self.cl_filter_class_var = V('cl_filter_class', 'Tutte', persist=False)
        self.cl_filter_height_var = V('cl_filter_height', 'Tutte', persist=False)
        self.cl_filter_hmin_var = V('cl_filter_hmin', '', persist=False)
        self.cl_filter_hmax_var = V('cl_filter_hmax', '', persist=False)
        self.cl_filter_file_var = V('cl_filter_file', '', persist=False)
        self.cl_xmin_var = V('cl_xmin', '-7.5')
        self.cl_xmax_var = V('cl_xmax', '7.5')
        self.cl_road_bin_var = V('cl_road_bin', '0.25')
        self.cl_percentile_var = V('cl_percentile', '10')
        self.cl_tolerance_var = V('cl_tolerance', '0.08')
        self.cl_hmin_var = V('cl_hmin', '1.5')
        self.cl_hmax_var = V('cl_hmax', '10.0')
        self.cl_obstacle_bin_var = V('cl_obstacle_bin', '0.10')
        self.cl_min_points_var = V('cl_min_points', '2')
        self.cl_detection_mode_var = V('cl_detection_mode', ROAD_METHOD_NEW, values=ROAD_METHODS)
        self.cl_seed_halfwidth_var = V('cl_seed_halfwidth', '1.25')
        self.cl_cell_width_var = V('cl_cell_width', '0.10')
        self.cl_max_step_var = V('cl_max_step', '0.12')
        self.cl_max_slope_var = V('cl_max_slope', '0.20')
        self.cl_model_tolerance_var = V('cl_model_tolerance', '0.20')
        self.cl_gap_cells_var = V('cl_gap_cells', '2')
        self.cl_vehicle_width_var = V('cl_vehicle_width', '2.55')
        self.cl_lateral_margin_var = V('cl_lateral_margin', '0.15')
        self.cl_vehicle_mode_var = V('cl_vehicle_mode', 'Posizione ottimale',
                                     values=["Centrata sulla traiettoria", "Posizione ottimale"])
        self.cl_enable_vehicle_corridor_var = V('cl_enable_vehicle_corridor', True, 'bool')
        self.cl_center_step_var = V('cl_center_step', '0.05')
        self.cl_persistence_var = V('cl_persistence', '1')
        self.cl_persistence_tolerance_var = V('cl_persistence_tolerance', '0.50')
        self.cl_plot_xmin_var = V('cl_plot_xmin', '-8')
        self.cl_plot_xmax_var = V('cl_plot_xmax', '12')
        self.cl_plot_y_offset_var = V('cl_plot_y_offset', '10')
        self.cl_section_display_mode_var = V('cl_section_display_mode', 'Leggibile', values=["Leggibile", "Metrica 1:1"])
        self.cl_graph_export_format_var = V('cl_graph_export_format', '.png',
                                            values=['.png', '.jpg', '.tif', '.pdf', '.svg'])
        self.cl_graph_export_dpi_var = V('cl_graph_export_dpi', '200', values=['150', '200', '300', '600'])
        self.cl_show_road_var = V('cl_show_road', True, 'bool')
        self.cl_show_road_bounds_var = V('cl_show_road_bounds', True, 'bool')
        self.cl_show_vehicle_var = V('cl_show_vehicle', True, 'bool')
        self.cl_show_critical_var = V('cl_show_critical', True, 'bool')
        self.cl_show_raw_points_var = V('cl_show_raw_points', True, 'bool')
        self.cl_bridge_gaps_var = V('cl_bridge_gaps', True, 'bool')
        self.cl_bridge_max_gap_var = V('cl_bridge_max_gap', '1.20')
        self.cl_bridge_max_dz_var = V('cl_bridge_max_dz', '0.18')
        self.cl_use_processes_var = V('cl_use_processes', True, 'bool')
        self.cl_use_intensity_var = V('cl_use_intensity', True, 'bool')
        self.cl_stop_at_edge_line_var = V('cl_stop_at_edge_line', False, 'bool')
        self.cl_curb_step_var = V('cl_curb_step', '0.05')
        self.cl_roughness_max_var = V('cl_roughness_max', '0.02')
        self.cl_max_empty_gap_var = V('cl_max_empty_gap', '0.30')
        self.cl_max_occlusion_var = V('cl_max_occlusion', '4.0')
        self.cl_marking_max_var = V('cl_marking_max', '0.60')
        self.cl_intensity_k_var = V('cl_intensity_k', '3.0')
        self.cl_barrier_max_height_var = V('cl_barrier_max_height', '1.2')
        self.cl_cluster_radius_var = V('cl_cluster_radius', '0.30')
        self.cl_cluster_min_points_var = V('cl_cluster_min_points', '10')
        self.cl_exclude_grounded_var = V('cl_exclude_grounded', True, 'bool')
        self.cl_vehicle_max_height_var = V('cl_vehicle_max_height', '4.3')
        self.cl_vehicle_max_width_var = V('cl_vehicle_max_width', '3.2')
        self.cl_required_height_var = V('cl_required_height', '4.50')
        self.cl_vertical_margin_var = V('cl_vertical_margin', '0.10')
        self.cl_color_intensity_var = V('cl_color_intensity', False, 'bool')
        self.cl_filter_verdict_var = V('cl_filter_verdict', 'Tutti', persist=False)
        self.also_las_var = V('also_las', True, 'bool')
        self.cl_progress_text_var = V('cl_progress_text', 'Pronto', persist=False)
        self.cl_summary_var = V('cl_summary', '', persist=False)
        # Barra di stato
        self.status_var = V('status', 'Pronto', persist=False)
        self.info_var = V('info', '', persist=False)

    def _init_style(self):
        style = ttk.Style(self.root)
        if not sys.platform.startswith('win') and 'clam' in style.theme_names():
            style.theme_use('clam')
        for name in ("TLabel", "TButton", "TCheckbutton"):
            style.configure(name, font=("Segoe UI", 10))
        style.configure("TLabelframe.Label", font=("Segoe UI", 10, "bold"))
        style.configure("Treeview", font=("Segoe UI", 9), rowheight=24)
        style.configure("Treeview.Heading", font=("Segoe UI", 9, "bold"))
        style.configure("Accent.TButton", font=("Segoe UI", 10, "bold"))
        style.configure("Invalid.TLabel", foreground="#c62828", font=("Segoe UI", 10, "bold"))
        style.configure("Hint.TLabel", foreground="#5f6368")
        style.configure("Summary.TLabel", font=("Segoe UI", 9, "bold"))

        def fixed_map(option):  # workaround Tk 8.6.9: colori dei tag Treeview ignorati
            return [e for e in style.map("Treeview", query_opt=option) if e[:2] != ("!disabled", "!selected")]
        try:
            style.map("Treeview", foreground=fixed_map("foreground"), background=fixed_map("background"))
        except Exception:
            pass

    # ------------------------------------------------------------------ menu e layout
    def _build_menu(self):
        menubar = tk.Menu(self.root)
        file_menu = tk.Menu(menubar, tearoff=False)
        file_menu.add_command(label="Apri traiettoria CSV…", accelerator="Ctrl+O", command=self._load_trajectory)
        file_menu.add_command(label="Apri nuvola LAS/LAZ…", accelerator="Ctrl+L", command=self._start_load_point_cloud)
        file_menu.add_command(label="Cartella di destinazione…", accelerator="Ctrl+D", command=self._select_output_dir)
        file_menu.add_separator()
        file_menu.add_command(label="Salva configurazione…", command=self._save_settings_as)
        file_menu.add_command(label="Carica configurazione…", command=self._load_settings_from)
        file_menu.add_command(label="Ripristina impostazioni predefinite", command=self._reset_settings)
        file_menu.add_separator()
        file_menu.add_command(label="Esci", accelerator="Ctrl+Q", command=self._on_closing)
        menubar.add_cascade(label="File", menu=file_menu)
        process_menu = tk.Menu(menubar, tearoff=False)
        process_menu.add_command(label="Visualizza anteprima sezioni", accelerator="F5", command=self._preview_profiles)
        process_menu.add_command(label="Estrai e salva profili", accelerator="Ctrl+E",
                                 command=self._start_extract_and_save_all)
        process_menu.add_command(label="Calcola traiettoria dal LAS", command=self._start_generate_las_axis)
        process_menu.add_command(label="Esporta planimetria sezioni (DXF)…", command=self._export_plan_dxf)
        process_menu.add_separator()
        process_menu.add_command(label="Interrompi operazione", accelerator="Esc", command=self._request_stop)
        menubar.add_cascade(label="Elaborazione", menu=process_menu)
        clearance_menu = tk.Menu(menubar, tearoff=False)
        clearance_menu.add_command(label="Usa le sezioni DXF estratte", command=self._use_extraction_output_for_clearance)
        clearance_menu.add_command(label="Calcola altezze libere", command=self._calculate_clearances)
        clearance_menu.add_separator()
        clearance_menu.add_command(label="Esporta riepilogo CSV", command=self._export_clearance_csv)
        clearance_menu.add_command(label="Esporta KML (tracciato e punti critici)", command=self._export_clearance_kml)
        clearance_menu.add_command(label="Esporta tutti i grafici", command=self._export_all_clearance_graphs)
        menubar.add_cascade(label="Altezze libere", menu=clearance_menu)
        help_menu = tk.Menu(menubar, tearoff=False)
        help_menu.add_command(label="Scorciatoie da tastiera", command=self._show_shortcuts)
        help_menu.add_command(label="Apri cartella impostazioni e registro", command=lambda: open_folder(SETTINGS_DIR))
        help_menu.add_command(label="Informazioni", command=self._show_about)
        menubar.add_cascade(label="Aiuto", menu=help_menu)
        self.root.config(menu=menubar)

    def _build_layout(self):
        outer = ttk.Frame(self.root)
        outer.pack(fill=tk.BOTH, expand=True)
        self._build_status_bar(outer)  # prima: resta visibile anche con finestre piccole
        self.notebook = ttk.Notebook(outer)
        self.notebook.pack(fill=tk.BOTH, expand=True, padx=6, pady=(6, 0))
        extraction_tab = ttk.Frame(self.notebook)
        clearance_tab = ttk.Frame(self.notebook)
        log_tab = ttk.Frame(self.notebook)
        self.notebook.add(extraction_tab, text="  Estrazione sezioni  ")
        self.notebook.add(clearance_tab, text="  Altezze libere  ")
        self.notebook.add(log_tab, text="  Registro  ")
        self._build_log_tab(log_tab)
        self._build_extraction_tab(extraction_tab)
        self._build_clearance_tab(clearance_tab)

    def _build_status_bar(self, parent):
        bar = ttk.Frame(parent, padding=(8, 3))
        bar.pack(fill=tk.X, side=tk.BOTTOM)
        ttk.Separator(parent).pack(fill=tk.X, side=tk.BOTTOM)
        self.cancel_button = ttk.Button(bar, text="Interrompi (Esc)", command=self._request_stop, state='disabled')
        self.cancel_button.pack(side=tk.RIGHT, padx=(6, 0))
        self.status_progress = ttk.Progressbar(bar, mode='determinate', maximum=100, length=240)
        self.status_progress.pack(side=tk.RIGHT, padx=6)
        ttk.Label(bar, textvariable=self.info_var, style="Hint.TLabel").pack(side=tk.RIGHT, padx=10)
        self.status_label = ttk.Label(bar, textvariable=self.status_var, anchor='w')
        self.status_label.pack(side=tk.LEFT, fill=tk.X, expand=True)

    def _build_log_tab(self, parent):
        bar = ttk.Frame(parent, padding=(6, 6))
        bar.pack(fill=tk.X)
        ttk.Button(bar, text="Salva registro…", command=self._save_log).pack(side=tk.LEFT)
        ttk.Button(bar, text="Pulisci", command=self._clear_log).pack(side=tk.LEFT, padx=6)
        ttk.Button(bar, text="Cartella registro errori", command=lambda: open_folder(SETTINGS_DIR)).pack(side=tk.LEFT)
        frame = ttk.Frame(parent, padding=(6, 0, 6, 6))
        frame.pack(fill=tk.BOTH, expand=True)
        self.log_text = tk.Text(frame, wrap=tk.WORD, state='disabled', font=("Consolas", 9), height=10)
        scrollbar = ttk.Scrollbar(frame, orient="vertical", command=self.log_text.yview)
        self.log_text.config(yscrollcommand=scrollbar.set)
        scrollbar.pack(side=tk.RIGHT, fill=tk.Y)
        self.log_text.pack(fill=tk.BOTH, expand=True)
        self.log_text.tag_configure('time', foreground='#80868b')
        self.log_text.tag_configure('warning', foreground='#b26a00')
        self.log_text.tag_configure('error', foreground='#c62828')
        self.log_text.tag_configure('success', foreground='#2e7d32')

    def _register_scroll_panel(self, panel):
        self._scroll_panels.append(panel)

    # --- costruttori di campi ---------------------------------------------------------
    def _param_entry(self, parent, label, var, name=None, spec=None, tooltip=None, width=14,
                     grid=None, lock=True):
        frame = ttk.Frame(parent)
        if grid is not None:
            frame.grid(row=grid[0], column=grid[1], sticky="ew", padx=2, pady=2)
        else:
            frame.pack(fill=tk.X, pady=2)
        lbl = ttk.Label(frame, text=label, width=25, anchor="w")
        lbl.pack(side=tk.LEFT, padx=(0, 6))
        entry = ttk.Entry(frame, textvariable=var, width=width)
        entry.pack(side=tk.LEFT, expand=True, fill=tk.X)
        if spec is not None and name is not None:
            self._field_specs[name] = (var, lbl, label.rstrip(': '), spec)
            var.trace_add('write', lambda *_a, n=name: self._check_field(n))
        text = tooltip or TOOLTIPS.get(name or "")
        if text:
            Tooltip(lbl, text)
            Tooltip(entry, text)
        if lock:
            self._lockable.append(entry)
        return entry

    def _combo(self, parent, label, var, values, name=None, command=None, tooltip=None, width=22, grid=None):
        frame = ttk.Frame(parent)
        if grid is not None:
            frame.grid(row=grid[0], column=grid[1], sticky="ew", padx=2, pady=2)
        else:
            frame.pack(fill=tk.X, pady=2)
        lbl = ttk.Label(frame, text=label, width=25, anchor="w")
        lbl.pack(side=tk.LEFT, padx=(0, 6))
        combo = ttk.Combobox(frame, textvariable=var, values=values, state='readonly', width=width)
        if command:
            combo.bind("<<ComboboxSelected>>", command)
        combo.pack(side=tk.LEFT, expand=True, fill=tk.X)
        text = tooltip or TOOLTIPS.get(name or "")
        if text:
            Tooltip(lbl, text)
            Tooltip(combo, text)
        self._lockable.append(combo)
        return combo

    def _check(self, parent, text, var, name=None, command=None, tooltip=None):
        widget = ttk.Checkbutton(parent, text=text, variable=var, command=command)
        widget.pack(anchor="w", pady=1)
        tip = tooltip or TOOLTIPS.get(name or "")
        if tip:
            Tooltip(widget, tip)
        self._lockable.append(widget)
        return widget

    def _button(self, parent, text, command, tooltip=None, style=None, lock=True, **pack):
        widget = ttk.Button(parent, text=text, command=command, style=style) if style else \
            ttk.Button(parent, text=text, command=command)
        if pack:
            widget.pack(**pack)
        if tooltip:
            Tooltip(widget, tooltip)
        if lock:
            self._lockable.append(widget)
        return widget

    def _path_row(self, parent, label, var, command, readonly=True, tooltip=None):
        ttk.Label(parent, text=label).pack(anchor=tk.W, pady=(4, 0))
        row = ttk.Frame(parent)
        row.pack(fill=tk.X)
        entry = ttk.Entry(row, textvariable=var, state='readonly' if readonly else 'normal')
        entry.pack(side=tk.LEFT, expand=True, fill=tk.X)
        button = ttk.Button(row, text="…", width=3, command=command)
        button.pack(side=tk.LEFT, padx=(5, 0))
        if tooltip:
            Tooltip(entry, tooltip)
        self._lockable.append(button)
        if not readonly:
            self._lockable.append(entry)
        return button

    # --- validazione ------------------------------------------------------------------
    @staticmethod
    def _parse_spec(text, spec):
        text = str(text).strip()
        if not text:
            if spec.get('empty_ok'):
                return None
            raise ValueError("campo obbligatorio")
        kind = spec.get('kind', 'float')
        if kind == 'classes':
            return parse_class_list(text)
        try:
            value = parse_int(text) if kind == 'int' else parse_float(text)
        except ValueError:
            raise ValueError("inserire un numero intero" if kind == 'int' else "inserire un numero") from None
        if not math.isfinite(value):
            raise ValueError("inserire un numero finito")
        low, high = spec.get('min'), spec.get('max')
        if low is not None and (value < low or (value == low and not spec.get('min_incl', True))):
            raise ValueError(f"deve essere {'≥' if spec.get('min_incl', True) else '>'} {low:g}")
        if high is not None and (value > high or (value == high and not spec.get('max_incl', True))):
            raise ValueError(f"deve essere {'≤' if spec.get('max_incl', True) else '<'} {high:g}")
        return value

    def _check_field(self, name):
        var, label, title, spec = self._field_specs[name]
        try:
            value = self._parse_spec(var.get(), spec)
        except ValueError as exc:
            label.configure(style='Invalid.TLabel')
            return False, None, f"{title}: {exc}"
        label.configure(style='TLabel')
        return True, value, None

    def _validate(self, names, title="Parametri non validi"):
        values, errors = {}, []
        for name in names:
            ok, value, error = self._check_field(name)
            if ok:
                values[name] = value
            else:
                errors.append(error)
        if errors:
            messagebox.showerror(title, "Correggere i campi evidenziati in rosso:\n\n• " + "\n• ".join(errors))
            return None
        return values

    # --- impostazioni persistenti -------------------------------------------------------
    def _collect_settings(self):
        data = {name: var.get() for name, var in self._settings_vars.items()}
        try:
            zoomed = self.root.state() == 'zoomed'
        except tk.TclError:
            zoomed = False
        data['_geometry'] = self.root.winfo_geometry()
        data['_zoomed'] = zoomed
        data['_last_dirs'] = dict(self._last_dirs)
        data['_version'] = APP_VERSION
        return data

    def _apply_settings(self, data, include_window=False):
        applied = 0
        for name, value in data.items():
            var = self._settings_vars.get(name)
            if var is None:
                continue
            allowed = self._allowed_values.get(name)
            if allowed is not None and value not in allowed:
                continue
            if isinstance(var, tk.BooleanVar) != isinstance(value, bool):
                continue
            try:
                var.set(value)
                applied += 1
            except (tk.TclError, ValueError, TypeError):
                pass
        dirs = data.get('_last_dirs')
        if isinstance(dirs, dict):
            self._last_dirs.update({k: v for k, v in dirs.items() if isinstance(v, str)})
        if include_window:
            geometry = data.get('_geometry')
            if isinstance(geometry, str) and re.fullmatch(r'\d+x\d+[+-]-?\d+[+-]-?\d+', geometry):
                try:
                    self.root.geometry(geometry)
                except tk.TclError:
                    pass
            if data.get('_zoomed') is True and sys.platform.startswith('win'):
                try:
                    self.root.state('zoomed')
                except tk.TclError:
                    pass
        for name in self._field_specs:
            self._check_field(name)
        return applied

    def _load_settings(self, path, startup=False):
        if not os.path.isfile(path):
            return False
        try:
            with open(path, 'r', encoding='utf-8') as stream:
                data = json.load(stream)
            if not isinstance(data, dict):
                raise ValueError("formato non valido")
        except Exception as exc:
            if not startup:
                messagebox.showerror("Configurazione", f"File di configurazione non leggibile:\n{exc}")
            LOGGER.warning("Impostazioni non lette da %s: %s", path, exc)
            return False
        applied = self._apply_settings(data, include_window=startup)
        if not startup:
            self._on_export_type_change()
            self._log(f"Configurazione caricata ({applied} parametri) da {os.path.basename(path)}.", 'success')
        return True

    def _write_settings(self, path):
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        temp = path + ".tmp"
        with open(temp, 'w', encoding='utf-8') as stream:
            json.dump(self._collect_settings(), stream, indent=2, ensure_ascii=False)
        os.replace(temp, path)

    def _save_settings_as(self):
        path = filedialog.asksaveasfilename(title="Salva configurazione", defaultextension=".json",
                                            initialdir=self._last_dirs.get('config'),
                                            initialfile="configurazione_estrattore.json",
                                            filetypes=[("Configurazione", "*.json")])
        if not path:
            return
        self._last_dirs['config'] = os.path.dirname(path)
        try:
            self._write_settings(path)
            self._log(f"Configurazione salvata in {path}", 'success')
        except OSError as exc:
            messagebox.showerror("Configurazione", f"Impossibile salvare:\n{exc}")

    def _load_settings_from(self):
        path = filedialog.askopenfilename(title="Carica configurazione", initialdir=self._last_dirs.get('config'),
                                          filetypes=[("Configurazione", "*.json"), ("Tutti i file", "*.*")])
        if path:
            self._last_dirs['config'] = os.path.dirname(path)
            self._load_settings(path)

    def _reset_settings(self):
        if not messagebox.askyesno("Impostazioni predefinite",
                                   "Ripristinare tutti i parametri ai valori predefiniti?"):
            return
        for name, var in self._settings_vars.items():
            try:
                var.set(self._defaults[name])
            except tk.TclError:
                pass
        for name in self._field_specs:
            self._check_field(name)
        self._on_export_type_change()
        self._log("Parametri ripristinati ai valori predefiniti.")

    # --- registro -----------------------------------------------------------------------
    def _log(self, message, level='info'):
        LOGGER.log({'warning': logging.WARNING, 'error': logging.ERROR}.get(level, logging.INFO), message)
        self.log_text.config(state='normal')
        self.log_text.insert(tk.END, time.strftime("[%H:%M:%S] "), ('time',))
        self.log_text.insert(tk.END, message + "\n", (level,))
        lines = int(self.log_text.index('end-1c').split('.')[0])
        if lines > 5000:
            self.log_text.delete('1.0', f'{lines - 5000}.0')
        self.log_text.see(tk.END)
        self.log_text.config(state='disabled')
        if level != 'info' or not self._busy:
            self._set_status(message, level)

    def _log_async(self, message, level='info'):
        self._post(self._log, message, level)

    def _crs_log(self, message):
        """I messaggi CRS arrivano anche dai thread di lavoro."""
        if threading.current_thread() is threading.main_thread():
            self._log(message)
        else:
            self._log_async(message)

    def _save_log(self):
        path = filedialog.asksaveasfilename(title="Salva registro", defaultextension=".txt",
                                            initialfile=time.strftime("registro_%Y%m%d_%H%M.txt"),
                                            filetypes=[("Testo", "*.txt")])
        if path:
            with open(path, 'w', encoding='utf-8') as stream:
                stream.write(self.log_text.get('1.0', tk.END))

    def _clear_log(self):
        self.log_text.config(state='normal')
        self.log_text.delete('1.0', tk.END)
        self.log_text.config(state='disabled')

    def _set_status(self, message, level='info'):
        self.status_var.set(message.splitlines()[0] if message else "")
        color = {'error': '#c62828', 'warning': '#b26a00', 'success': '#2e7d32'}.get(level, '')
        try:
            self.status_label.configure(foreground=color)
        except tk.TclError:
            pass

    def _update_info_bar(self):
        parts = []
        if self.point_cloud is not None:
            parts.append(f"Nuvola: {len(self.point_cloud):,} punti in RAM".replace(',', '.'))
        elif self.las_files_indexed:
            parts.append(f"Nuvola: {len(self.las_files_indexed)} file (Low RAM)")
        if self.trajectory_data is not None:
            parts.append(("Asse LAS" if self.trajectory_source == 'LAS_ONLY' else "Traiettoria") +
                         f": {len(self.trajectory_data)} nodi")
        if self.profiles:
            parts.append(f"Sezioni: {len(self.profiles)}")
        crs = self.point_cloud_crs or self.trajectory_crs
        if crs is not None:
            parts.append(f"CRS {self._crs_label(crs)}")
        self.info_var.set("   ·   ".join(parts))

    # --- coda UI e operazioni in background ------------------------------------------------
    def _post(self, function, *args, **kwargs):
        """Esegue function nel thread della GUI (unico modo sicuro di toccare Tk dai thread)."""
        self._ui_queue.put((function, args, kwargs))

    def _drain_ui_queue(self):
        deadline = time.perf_counter() + 0.04
        while time.perf_counter() < deadline:
            try:
                function, args, kwargs = self._ui_queue.get_nowait()
            except queue.Empty:
                break
            try:
                function(*args, **kwargs)
            except Exception:
                LOGGER.exception("Errore in un aggiornamento dell'interfaccia")
        if not self._closing:
            self.root.after(30, self._drain_ui_queue)

    def _progress(self, percent, text=None, force=False):
        """Avanzamento dai thread di lavoro (limitato a ~10 aggiornamenti al secondo)."""
        now = time.perf_counter()
        if not force and now - self._last_progress_post < 0.1:
            return
        self._last_progress_post = now
        self._post(self._apply_progress, percent, text)

    def _apply_progress(self, percent, text=None):
        self.status_progress.config(value=max(0.0, min(100.0, float(percent))))
        if text:
            self.status_var.set(text)

    def _run_task(self, name, target, *args, on_success=None, cancellable=True):
        """Avvia un'operazione lunga in background: GUI bloccata, barra di avanzamento,
        pulsante Interrompi, errori riportati in modo uniforme."""
        if self._busy:
            messagebox.showinfo("Operazione in corso", f"Attendere il termine di: {self._task_name}")
            return False
        self._busy = True
        self._task_name = name
        self._cancel.clear()
        self._set_controls_enabled(False)
        self.cancel_button.config(state='normal' if cancellable else 'disabled')
        self.status_progress.config(value=0)
        self._set_status(f"{name}…")
        started = time.perf_counter()

        def runner():
            try:
                outcome = ("ok", target(*args))
            except TaskCancelled:
                outcome = ("cancel", None)
            except Exception as exc:
                LOGGER.exception("Errore in %s", name)
                outcome = ("error", exc)
            self._post(self._task_finished, name, outcome, on_success, time.perf_counter() - started)

        threading.Thread(target=runner, name=name, daemon=True).start()
        return True

    def _task_finished(self, name, outcome, on_success, elapsed):
        self._busy = False
        self._task_name = ""
        self.cancel_button.config(state='disabled')
        self._set_controls_enabled(True)
        kind, payload = outcome
        if kind == "ok":
            self.status_progress.config(value=100)
            if on_success is not None:
                try:
                    on_success(payload)
                except Exception as exc:
                    LOGGER.exception("Errore nel completamento di %s", name)
                    self._log(f"{name}: errore nel completamento: {exc}", 'error')
                    messagebox.showerror(name, self._friendly_error(exc))
            else:
                self._log(f"{name} completato in {elapsed:.1f} s.", 'success')
        elif kind == "cancel":
            self.status_progress.config(value=0)
            self._log(f"{name}: operazione interrotta dall'utente.", 'warning')
        else:
            self.status_progress.config(value=0)
            self._log(f"{name}: {payload}", 'error')
            messagebox.showerror(name, self._friendly_error(payload))

    @staticmethod
    def _friendly_error(exc):
        text = str(exc) or exc.__class__.__name__
        if isinstance(exc, MemoryError):
            return ("Memoria insufficiente per completare l'operazione.\n"
                    "Attivare la «Modalità Basso Consumo RAM» e ricaricare la nuvola.")
        if "LazBackend" in text or "lazrs" in text.lower():
            return text + "\n\nPer leggere i file LAZ installare: pip install lazrs"
        if isinstance(exc, PermissionError):
            return f"Accesso negato: {text}\nVerificare che il file non sia aperto in un altro programma."
        return text

    def _request_stop(self):
        if self._busy:
            self._cancel.set()
            self._set_status(f"Interruzione di «{self._task_name}» in corso…", 'warning')

    def _set_controls_enabled(self, enabled):
        for widget in self._lockable:
            try:
                if enabled:
                    widget.config(state='readonly' if isinstance(widget, ttk.Combobox) else 'normal')
                else:
                    widget.config(state='disabled')
            except tk.TclError:
                pass
        if enabled:
            self._on_export_type_change()
        self._update_profile_nav()

    # --- tastiera e rotella -------------------------------------------------------------
    def _bind_shortcuts(self):
        bind = self.root.bind
        bind('<Control-o>', lambda e: self._load_trajectory())
        bind('<Control-l>', lambda e: self._start_load_point_cloud())
        bind('<Control-d>', lambda e: self._select_output_dir())
        bind('<Control-e>', lambda e: self._start_extract_and_save_all())
        bind('<Control-q>', lambda e: self._on_closing())
        bind('<F5>', lambda e: self._preview_profiles())
        bind('<Escape>', lambda e: self._request_stop())
        for key, step in (('<Left>', -1), ('<Right>', 1), ('<Prior>', -10), ('<Next>', 10),
                          ('<Home>', 'first'), ('<End>', 'last')):
            bind(key, lambda e, s=step: self._on_nav_key(e, s))
        self.root.bind_all('<MouseWheel>', self._on_global_wheel, add='+')
        self.root.bind_all('<Button-4>', self._on_global_wheel, add='+')
        self.root.bind_all('<Button-5>', self._on_global_wheel, add='+')
        # Le combobox non cambiano valore con la rotella: scorre il pannello (niente modifiche accidentali).
        for sequence in ('<MouseWheel>', '<Button-4>', '<Button-5>'):
            self.root.bind_class('TCombobox', sequence, self._on_combobox_wheel)

    def _focus_is_text_input(self):
        try:
            widget = self.root.focus_get()
        except (KeyError, tk.TclError):
            return True
        return widget is not None and widget.winfo_class() in self.TEXT_INPUT_CLASSES

    def _on_nav_key(self, _event, step):
        if self._focus_is_text_input() or not self.profiles:
            return
        try:
            if self.notebook.index(self.notebook.select()) != 0:
                return
        except tk.TclError:
            return
        if step == 'first':
            self._show_profile(0)
        elif step == 'last':
            self._show_profile(len(self.profiles) - 1)
        else:
            self._step_profile(step)

    def _wheel_steps(self, event):
        if getattr(event, 'num', None) == 4:
            return -1
        if getattr(event, 'num', None) == 5:
            return 1
        delta = getattr(event, 'delta', 0)
        if delta == 0:
            return 0
        if abs(delta) >= 120:
            return int(-delta / 120)
        return -1 if delta > 0 else 1

    def _panel_under_pointer(self, event):
        try:
            widget = self.root.winfo_containing(event.x_root, event.y_root)
        except (KeyError, tk.TclError):
            return None
        while widget is not None:
            for panel in self._scroll_panels:
                if widget is panel or widget is panel.canvas:
                    return panel
            widget = getattr(widget, 'master', None)
        return None

    def _on_global_wheel(self, event):
        panel = self._panel_under_pointer(event)
        if panel is not None:
            steps = self._wheel_steps(event)
            if steps:
                panel.scroll(steps)

    def _on_combobox_wheel(self, event):
        self._on_global_wheel(event)
        return "break"

    # --- finestre informative -------------------------------------------------------------
    def _show_shortcuts(self):
        messagebox.showinfo("Scorciatoie da tastiera",
                            "Ctrl+O\tApri traiettoria CSV\n"
                            "Ctrl+L\tApri nuvola LAS/LAZ\n"
                            "Ctrl+D\tCartella di destinazione\n"
                            "F5\tVisualizza anteprima sezioni\n"
                            "Ctrl+E\tEstrai e salva profili\n"
                            "Esc\tInterrompi l'operazione in corso\n"
                            "← / →\tProfilo precedente / successivo\n"
                            "PagSu / PagGiù\t10 profili indietro / avanti\n"
                            "Inizio / Fine\tPrimo / ultimo profilo\n"
                            "Ctrl+Q\tEsci")

    def _show_about(self):
        try:
            import scipy
            scipy_version = scipy.__version__
        except Exception:
            scipy_version = "?"
        ezdxf = _get_ezdxf()
        messagebox.showinfo(
            "Informazioni",
            f"{APP_NAME}\nVersione {APP_VERSION}\n\n"
            f"Python {sys.version.split()[0]} · NumPy {np.__version__} · SciPy {scipy_version}\n"
            f"laspy {laspy.__version__} · Matplotlib {matplotlib.__version__}\n"
            f"Decompressore LAZ: {laz_backend_label()}\n"
            f"pyproj: {'disponibile' if CRS is not None else 'non installato (pip install pyproj)'}\n"
            f"ezdxf: {'disponibile' if ezdxf else 'non installato (solo per DXF esterni)'}\n"
            f"CPU disponibili: {os.cpu_count() or 1}\n\n"
            f"Impostazioni e registro errori:\n{SETTINGS_DIR}")

    # ================================================================== SCHEDA ESTRAZIONE
    def _build_extraction_tab(self, parent):
        paned = ttk.PanedWindow(parent, orient=tk.HORIZONTAL)
        paned.pack(fill=tk.BOTH, expand=True)
        panel = ScrollableFrame(paned, width=440)
        self._register_scroll_panel(panel)
        paned.add(panel, weight=0)
        plots = ttk.PanedWindow(paned, orient=tk.VERTICAL)
        paned.add(plots, weight=1)
        c = panel.inner

        files = ttk.LabelFrame(c, text="1. File", padding=8)
        files.pack(fill=tk.X, pady=(0, 8))
        self.load_traj_button = self._path_row(files, "Traiettoria (.csv):", self.traj_path_var, self._load_trajectory)
        self.load_pc_button = self._path_row(files, "Nuvola/e (.las / .laz):", self.pc_path_var,
                                             self._start_load_point_cloud)
        self.select_out_button = self._path_row(
            files, "Cartella destinazione:", self.out_dir_var, self._select_output_dir, readonly=False,
            tooltip="Cartella in cui salvare profili e report (si può anche digitare il percorso).")
        ttk.Label(files, text="Riproiezione nuvola:").pack(anchor=tk.W, pady=(6, 0))
        self.reproject_utm_combo = ttk.Combobox(files, textvariable=self.reproject_utm_var, values=self.UTM_CHOICES,
                                                state='readonly')
        self.reproject_utm_combo.pack(fill=tk.X)
        self._lockable.append(self.reproject_utm_combo)
        row = ttk.Frame(files)
        row.pack(fill=tk.X, pady=(4, 0))
        row.columnconfigure((0, 1), weight=1, uniform="reproject")
        self.reproject_button = self._button(row, "Riproietta nuvola", self._start_reproject_point_cloud,
                                             tooltip=TOOLTIPS['reproject'])
        self.reproject_button.grid(row=0, column=0, sticky="ew", padx=(0, 3))
        self.export_pc_button = self._button(row, "Esporta nuvola", self._start_export_point_cloud,
                                             tooltip=TOOLTIPS['export_pc'])
        self.export_pc_button.grid(row=0, column=1, sticky="ew", padx=(3, 0))
        ttk.Label(files, textvariable=self.reproject_progress_var, style="Hint.TLabel",
                  wraplength=390).pack(anchor=tk.W)

        general = ttk.LabelFrame(c, text="2. Opzioni generali", padding=8)
        general.pack(fill=tk.X, pady=(0, 8))
        self._check(general, "Modalità Basso Consumo RAM", self.low_ram_mode, name='low_ram_mode')
        self._check(general, "Colora per intensità", self.color_by_intensity, name='color_by_intensity',
                    command=self._update_previews)
        self._check(general, "Visualizza nuvola su mappa", self.show_pc_on_map, name='show_pc_on_map',
                    command=lambda: self._redraw_map(keep_view=True))
        self._check(general, "Genera report coordinate", self.generate_report_var, name='generate_report')
        self._combo(general, "Scala intensità:", self.intensity_mode_var, self.INTENSITY_MODES,
                    name='intensity_mode', command=self._update_previews)
        self._param_entry(general, "Escludi classi LAS:", self.excluded_classes_var, name='excluded_classes',
                          spec={'kind': 'classes', 'empty_ok': True})
        self.generate_las_axis_button = self._button(general, "Calcola traiettoria dal LAS",
                                                     self._start_generate_las_axis, tooltip=TOOLTIPS['las_axis'],
                                                     fill=tk.X, pady=(6, 4))
        self._param_entry(general, "Nome strada:", self.road_name_var, name='road_name')
        self._param_entry(general, "Km iniziale:", self.km_start_var)
        self._param_entry(general, "Km finale:", self.km_end_var)

        params = ttk.LabelFrame(c, text="3. Parametri sezioni", padding=8)
        params.pack(fill=tk.X, pady=(0, 8))
        positive = {'min': 0.0, 'min_incl': False}
        self.interval_entry = self._param_entry(params, "Intervallo (m):", self.interval_var, name='interval',
                                                spec=positive)
        self.width_entry = self._param_entry(params, "Larghezza (m):", self.width_var, name='width', spec=positive)
        self.thickness_entry = self._param_entry(params, "Spessore (m):", self.thickness_var, name='thickness',
                                                 spec=positive)

        preview = ttk.LabelFrame(c, text="4. Anteprima", padding=8)
        preview.pack(fill=tk.X, pady=(0, 8))
        self._param_entry(preview, "Dimensione punti:", self.preview_point_size_var, name='preview_point_size',
                          spec=positive)
        self._combo(preview, "Colore sfondo:", self.preview_bg_color_var, ['white', 'black', 'gray'],
                    command=self._update_previews)
        self._combo(preview, "Colore punti:", self.preview_point_color_var, ['black', 'blue', 'green', 'red'],
                    command=self._update_previews)
        self._check(preview, "Mostra assi e griglia", self.preview_axes_var, name='preview_axes',
                    command=self._replot_current_profile)

        output = ttk.LabelFrame(c, text="5. Output", padding=8)
        output.pack(fill=tk.X, pady=(0, 8))
        self.export_type_combo = self._combo(output, "Tipo esportazione:", self.export_type_var, self.EXPORT_TYPES,
                                             command=self._on_export_type_change)
        self._image_only_widgets = [
            self._param_entry(output, "Dimensione punti:", self.output_point_size_var, name='output_point_size',
                              spec=positive),
            self._combo(output, "Colore sfondo:", self.output_bg_color_var, ['white', 'black', 'transparent']),
            self._combo(output, "Mappa colori:", self.colormap_var, self.COLORMAPS, command=self._update_previews),
            self._combo(output, "Formato immagine:", self.image_format_var, ['.jpg', '.png', '.tif', '.pdf', '.svg']),
            self._combo(output, "Risoluzione (DPI):", self.dpi_var, ['150', '300', '600']),
            self._combo(output, "Colore punti:", self.output_point_color_var, ['black', 'blue', 'green', 'red']),
            self._check(output, "Titolo con dati della sezione", self.image_title_var, name='image_title'),
            self._check(output, "Assi metrici e griglia", self.image_axes_var, name='image_axes'),
        ]
        self._check(output, "Salva anche sezioni LAS con intensità (per le altezze libere)", self.also_las_var,
                    name='also_las')
        self._combo(output, "Formato report:", self.report_format_var, ['.txt', '.csv'])
        self._combo(output, "Delimitatore report:", self.report_delimiter_var, [';', ',', 'Tab'])

        actions = ttk.LabelFrame(c, text="6. Azioni", padding=8)
        actions.pack(fill=tk.X, pady=(0, 8))
        self.preview_button = self._button(actions, "Visualizza anteprima sezioni   (F5)", self._preview_profiles,
                                           fill=tk.X, pady=(0, 4))
        self.extract_button = self._button(actions, "Estrai e salva profili   (Ctrl+E)",
                                           self._start_extract_and_save_all, style="Accent.TButton", fill=tk.X)
        range_frame = ttk.Frame(actions)
        range_frame.pack(fill=tk.X, pady=6)
        ttk.Label(range_frame, text="Da profilo N:").pack(side=tk.LEFT)
        for var, label in ((self.profile_range_start, None), (self.profile_range_end, "a:")):
            if label:
                ttk.Label(range_frame, text=label).pack(side=tk.LEFT, padx=(6, 0))
            entry = ttk.Entry(range_frame, textvariable=var, width=8)
            entry.pack(side=tk.LEFT, padx=4)
            Tooltip(entry, TOOLTIPS['range'])
            self._lockable.append(entry)
        self._button(actions, "Esporta planimetria sezioni (DXF)…", self._export_plan_dxf,
                     tooltip=TOOLTIPS['plan_dxf'], fill=tk.X)

        # --- Mappa ---
        map_box = ttk.LabelFrame(plots, text="Mappa 2D – traiettoria e sezioni (clic su una sezione per l'anteprima)",
                                 padding=4)
        plots.add(map_box, weight=3)
        self.fig_map = Figure(figsize=(7, 4.5), dpi=100)
        self.ax_map = self.fig_map.add_subplot(111)
        self.fig_map.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
        self.ax_map.set_aspect('equal', adjustable='box')
        self.ax_map.axis('off')
        self.canvas_map = self._FigureCanvasTkAgg(self.fig_map, master=map_box)
        toolbar_frame = ttk.Frame(map_box)
        toolbar_frame.pack(side=tk.TOP, fill=tk.X)
        self.map_toolbar = self._NavigationToolbar2Tk(self.canvas_map, toolbar_frame, pack_toolbar=False)
        self.map_toolbar.update()
        self.map_toolbar.pack(side=tk.LEFT)
        self.canvas_map.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.canvas_map.mpl_connect('pick_event', self._on_pick)

        # --- Profilo ---
        profile_box = ttk.LabelFrame(plots, text="Profilo selezionato", padding=4)
        plots.add(profile_box, weight=2)
        nav = ttk.Frame(profile_box)
        nav.pack(fill=tk.X, pady=(0, 2))
        self.prev_button = ttk.Button(nav, text="◀", width=3, command=lambda: self._step_profile(-1))
        self.prev_button.pack(side=tk.LEFT)
        Tooltip(self.prev_button, "Profilo precedente (←)")
        self.profile_spin = ttk.Spinbox(nav, from_=1, to=1, width=7, textvariable=self.profile_nav_var,
                                        command=self._on_profile_spin)
        self.profile_spin.pack(side=tk.LEFT, padx=3)
        self.profile_spin.bind('<Return>', lambda e: self._on_profile_spin())
        self.profile_count_label = ttk.Label(nav, text="di 0")
        self.profile_count_label.pack(side=tk.LEFT)
        self.next_button = ttk.Button(nav, text="▶", width=3, command=lambda: self._step_profile(1))
        self.next_button.pack(side=tk.LEFT, padx=(3, 0))
        Tooltip(self.next_button, "Profilo successivo (→)")
        ttk.Label(nav, textvariable=self.profile_info_var, style="Hint.TLabel").pack(side=tk.LEFT, padx=12)
        self.save_single_button = ttk.Button(nav, text="Salva profilo attuale", command=self._save_single_profile,
                                             state="disabled")
        self.save_single_button.pack(side=tk.RIGHT)
        self.fig_profile = Figure(figsize=(7, 3.4), dpi=100)
        self.ax_profile = self.fig_profile.add_subplot(111)
        self.canvas_profile = self._FigureCanvasTkAgg(self.fig_profile, master=profile_box)
        toolbar_frame = ttk.Frame(profile_box)
        toolbar_frame.pack(side=tk.TOP, fill=tk.X)
        self.profile_toolbar = self._NavigationToolbar2Tk(self.canvas_profile, toolbar_frame, pack_toolbar=False)
        self.profile_toolbar.update()
        self.profile_toolbar.pack(side=tk.LEFT)
        self.canvas_profile.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self._draw_profile_placeholder("Visualizza l'anteprima delle sezioni e seleziona una sezione sulla mappa")

    def _on_export_type_change(self, event=None):
        if self._busy:
            return
        is_image = self.export_type_var.get() == 'Immagine'
        for widget in self._image_only_widgets:
            enabled = 'readonly' if isinstance(widget, ttk.Combobox) else 'normal'
            widget.config(state=enabled if is_image else 'disabled')

    # ------------------------------------------------------------------ CRS
    def _read_trajectory_crs(self, filepath, dataframe=None):
        """Rileva il CRS della traiettoria da colonna EPSG/CRS/SRID o file .prj/.wkt/.crs."""
        if CRS is None:
            return None
        if dataframe is not None:
            for col in dataframe.columns:
                if str(col).strip().lower() in ("epsg", "crs", "srid", "sistema_riferimento"):
                    values = dataframe[col].dropna()
                    if not values.empty:
                        try:
                            return CRS.from_user_input(str(values.iloc[0]).strip())
                        except Exception:
                            pass
        base = os.path.splitext(filepath)[0]
        for ext in (".prj", ".wkt", ".crs"):
            sidecar = base + ext
            if os.path.isfile(sidecar):
                try:
                    with open(sidecar, "r", encoding="utf-8-sig") as stream:
                        return CRS.from_user_input(stream.read().strip())
                except Exception as exc:
                    self._crs_log(f"CRS traiettoria non leggibile da {os.path.basename(sidecar)}: {exc}")
        return None

    @staticmethod
    def _crs_label(crs):
        if crs is None:
            return "non definito"
        auth = crs.to_authority()
        return f"{auth[0]}:{auth[1]}" if auth else crs.name

    @staticmethod
    def _transform_xyz(xyz, transformer):
        if transformer is None or len(xyz) == 0:
            return np.asarray(xyz, dtype=float)
        x, y, z = transformer.transform(xyz[:, 0], xyz[:, 1], xyz[:, 2])
        return np.column_stack((x, y, z))

    @staticmethod
    def _distance_to_bbox_xy(xy, bbox):
        dx = np.maximum.reduce((bbox[0] - xy[:, 0], np.zeros(len(xy)), xy[:, 0] - bbox[2]))
        dy = np.maximum.reduce((bbox[1] - xy[:, 1], np.zeros(len(xy)), xy[:, 1] - bbox[3]))
        return np.hypot(dx, dy)

    def _verify_trajectory_geometry(self):
        """Verifica geometricamente una traiettoria priva di CRS rispetto all'estensione LAS."""
        if self.trajectory_data is None or self.point_cloud_bounds is None:
            return None
        xy = np.asarray(self.trajectory_data[:, :2], dtype=float)
        xy = xy[np.isfinite(xy).all(axis=1)]
        if len(xy) == 0:
            raise ValueError("La traiettoria non contiene coordinate XY valide.")
        bbox = np.asarray(self.point_cloud_bounds, dtype=float)
        cloud_diag = float(np.hypot(bbox[2] - bbox[0], bbox[3] - bbox[1]))
        tolerance = max(10.0, min(100.0, cloud_diag * 0.01))
        distances = self._distance_to_bbox_xy(xy, bbox)
        inside_fraction = float(np.mean(distances == 0.0))
        near_fraction = float(np.mean(distances <= tolerance))
        median_distance = float(np.median(distances))
        minimum_distance = float(np.min(distances))
        traj_diag = float(np.hypot(*(np.max(xy, axis=0) - np.min(xy, axis=0))))
        scale_ratio = traj_diag / cloud_diag if cloud_diag > 0 else 0.0
        compatible = ((inside_fraction >= 0.10 or near_fraction >= 0.25 or minimum_distance <= tolerance)
                      and 1e-6 <= scale_ratio <= 100.0)
        self.crs_geometry_compatible = compatible
        self._crs_log(f"Verifica geometrica CRS: punti interni {inside_fraction:.1%}, punti entro "
                      f"{tolerance:.1f} m {near_fraction:.1%}, distanza mediana {median_distance:.2f} m.")
        if compatible:
            if self.point_cloud_crs is None and self.trajectory_crs is not None:
                self.point_cloud_crs = self.trajectory_crs
                self._crs_log("Compatibilita geometrica OK: le LAS prive di CRS vengono assunte nel CRS "
                              f"della traiettoria ({self._crs_label(self.trajectory_crs)}).")
                return True
            self.trajectory_crs = self.point_cloud_crs
            self._crs_log("Compatibilita geometrica OK: la traiettoria, pur senza CRS dichiarato, viene assunta "
                          f"nel CRS delle LAS ({self._crs_label(self.point_cloud_crs)}). Nessuna trasformazione.")
            return True
        raise ValueError(
            "La traiettoria non dichiara il CRS e le coordinate non sono geometricamente compatibili con la "
            f"point cloud ({self._crs_label(self.point_cloud_crs)}). Distanza minima dall'estensione LAS: "
            f"{minimum_distance:.2f} m; distanza mediana: {median_distance:.2f} m. Non è possibile determinare "
            "automaticamente il CRS sorgente della traiettoria.")

    def _ensure_crs_compatibility(self):
        """Armonizza CRS dichiarati o valida geometricamente la traiettoria senza CRS."""
        if self.trajectory_data is None or self.point_cloud_bounds is None:
            return
        if self.trajectory_crs is None or self.point_cloud_crs is None:
            self._verify_trajectory_geometry()
            return
        if self.trajectory_crs.equals(self.point_cloud_crs):
            self.crs_geometry_compatible = True
            self._crs_log("Verifica CRS completata: traiettoria e point cloud sono compatibili (" +
                          self._crs_label(self.point_cloud_crs) + ").")
            return
        if Transformer is None:
            raise RuntimeError("CRS differenti ma pyproj non è installato. Eseguire: pip install pyproj")
        source, target = self._crs_label(self.trajectory_crs), self._crs_label(self.point_cloud_crs)
        transformer = Transformer.from_crs(self.trajectory_crs, self.point_cloud_crs, always_xy=True)
        self.trajectory_data = self._transform_xyz(self.trajectory_data, transformer)
        self.trajectory_crs = self.point_cloud_crs
        self.crs_geometry_compatible = True
        self._reset_profiles()
        self._crs_log(f"CRS armonizzati: traiettoria trasformata da {source} a {target}.")

    def _prepare_las_crs(self, filepaths, forced_target_crs=None):
        """Legge i CRS LAS, definisce il CRS comune e calcola l'estensione di lavoro."""
        self._las_crs_by_path = {}
        self._las_transformers = {}
        self.point_cloud_bounds = None
        detected, raw_bounds = [], {}
        for fp in filepaths:
            with open_las(fp) as reader:
                try:
                    crs = reader.header.parse_crs()
                except Exception:
                    crs = None
                raw_bounds[fp] = [reader.header.x_min, reader.header.y_min, reader.header.x_max, reader.header.y_max]
            self._las_crs_by_path[fp] = crs
            if crs is not None:
                detected.append(crs)
        self.point_cloud_crs = forced_target_crs or (detected[0] if detected else None)
        if self.point_cloud_crs is None:
            self._crs_log("AVVISO CRS: nessun LAS dichiara un CRS; la compatibilità sarà verificata solo geometricamente.")
        transformed_bounds = []
        for fp, source_crs in self._las_crs_by_path.items():
            transformer = None
            if self.point_cloud_crs is not None and source_crs is None:
                self._crs_log(f"AVVISO CRS: {os.path.basename(fp)} non dichiara un CRS; assunto "
                              f"{self._crs_label(self.point_cloud_crs)}.")
            elif self.point_cloud_crs is not None and not source_crs.equals(self.point_cloud_crs):
                if Transformer is None:
                    raise RuntimeError("I file LAS hanno CRS differenti ma pyproj non è installato: pip install pyproj")
                transformer = Transformer.from_crs(source_crs, self.point_cloud_crs, always_xy=True)
                self._crs_log(f"CRS LAS: {os.path.basename(fp)} sarà trasformato da {self._crs_label(source_crs)} "
                              f"a {self._crs_label(self.point_cloud_crs)}.")
            self._las_transformers[fp] = transformer
            bounds = raw_bounds[fp]
            if transformer is not None:
                bounds = list(transformer.transform_bounds(*bounds, densify_pts=21))
            transformed_bounds.append(bounds)
        if transformed_bounds:
            self.point_cloud_bounds = [min(b[0] for b in transformed_bounds), min(b[1] for b in transformed_bounds),
                                       max(b[2] for b in transformed_bounds), max(b[3] for b in transformed_bounds)]

    def _selected_utm_crs(self):
        code = {'UTM 32N - EPSG:32632': 32632, 'UTM 33N - EPSG:32633': 32633,
                'UTM 34N - EPSG:32634': 32634}[self.reproject_utm_var.get()]
        return CRS.from_epsg(code)

    # ------------------------------------------------------------------ caricamento dati
    def _ask_open(self, key, title, filetypes, multiple=False):
        function = filedialog.askopenfilenames if multiple else filedialog.askopenfilename
        result = function(title=title, filetypes=filetypes, initialdir=self._last_dirs.get(key) or None)
        if result:
            first = result[0] if multiple else result
            self._last_dirs[key] = os.path.dirname(first)
        return result

    def _load_trajectory(self):
        if self._busy:
            return
        filepath = self._ask_open('trajectory', "Seleziona il file della traiettoria",
                                  [("CSV", "*.csv"), ("Tutti i file", "*.*")])
        if not filepath:
            return
        try:
            data, dataframe, columns = read_trajectory_csv(filepath)
        except Exception as exc:
            messagebox.showerror("Errore caricamento", f"Impossibile leggere il file di traiettoria:\n{exc}")
            self._log(f"Traiettoria non caricata: {exc}", 'error')
            return
        self.traj_path_var.set(filepath)
        self.trajectory_data = data
        self.trajectory_source = 'CSV'
        self._reset_profiles()
        self.trajectory_crs = self._read_trajectory_crs(filepath, dataframe)
        length = float(np.sum(np.linalg.norm(np.diff(data[:, :2], axis=0), axis=1)))
        self._log(f"Traiettoria caricata: {len(data)} punti, sviluppo {length:.1f} m, colonne "
                  f"{', '.join(map(str, columns))}, CRS {self._crs_label(self.trajectory_crs)}.", 'success')
        try:
            self._ensure_crs_compatibility()
        except Exception as exc:
            self.crs_geometry_compatible = False
            self._log(f"Traiettoria non compatibile con la nuvola: {exc}", 'warning')
            messagebox.showwarning("Compatibilità CRS", f"Traiettoria caricata, ma:\n\n{exc}")
        self._draw_profile_placeholder("Visualizza l'anteprima delle sezioni (F5)")
        self._redraw_map()
        self._update_profile_nav()
        self._update_info_bar()

    def _clear_point_cloud(self):
        """Libera la nuvola corrente prima di caricarne una nuova (evita il doppio uso di RAM)."""
        self.point_cloud = None
        self.kdtree = None
        self.las_files_indexed = []
        self.pc_overview_data = None
        self.intensity_auto_range = None
        for profile in self.profiles:
            profile.pop('profile_data_transformed', None)
            profile.pop('profile_data_params', None)

    def _start_load_point_cloud(self):
        if self._busy:
            return
        values = self._validate(['excluded_classes'])
        if values is None:
            return
        filepaths = self._ask_open('cloud', "Seleziona uno o più file di nuvola di punti",
                                   [("LAS/LAZ", "*.las *.laz"), ("Tutti i file", "*.*")], multiple=True)
        if not filepaths:
            return
        self.point_cloud_source_files = list(filepaths)
        self.pc_path_var.set(filepaths[0] if len(filepaths) == 1 else f"{len(filepaths)} file selezionati")
        self.export_point_cloud_crs = None
        self.export_point_cloud_target_epsg = None
        self.reproject_progress_var.set('')
        self._clear_point_cloud()
        self._redraw_map(keep_view=True)
        self._run_task("Caricamento nuvola", self._task_load_point_cloud, list(filepaths), self.low_ram_mode.get(),
                       values['excluded_classes'] or frozenset(), None, False,
                       on_success=self._on_point_cloud_loaded)

    def _task_load_point_cloud(self, filepaths, use_low_ram, excluded, forced_target_crs, internal_reprojection):
        started = time.perf_counter()
        self._log_async(f"Caricamento di {len(filepaths)} file in modalità {'Low RAM' if use_low_ram else 'RAM'}"
                        + (f", classi escluse: {sorted(excluded)}" if excluded else "") + "…")
        self._progress(1, "Lettura intestazioni e CRS…", force=True)
        self._prepare_las_crs(filepaths, forced_target_crs=forced_target_crs)
        if forced_target_crs is not None and self.trajectory_data is not None:
            # La traiettoria non dichiara CRS: il fuso scelto è il suo CRS operativo.
            self.trajectory_crs = forced_target_crs
        compatibility_error = None
        try:
            self._ensure_crs_compatibility()
        except ValueError as exc:
            self.crs_geometry_compatible = False
            if forced_target_crs is not None:
                raise
            compatibility_error = str(exc)
        result = {'files': filepaths, 'low_ram': use_low_ram, 'excluded': excluded,
                  'compatibility_error': compatibility_error, 'internal': internal_reprojection,
                  'forced': forced_target_crs}
        if use_low_ram:
            indexed = []
            for fp in filepaths:
                with open_las(fp) as reader:
                    bbox = [reader.header.x_min, reader.header.y_min, reader.header.x_max, reader.header.y_max]
                transformer = self._las_transformers.get(fp)
                if transformer is not None:
                    bbox = list(transformer.transform_bounds(*bbox, densify_pts=21))
                indexed.append({'path': fp, 'bbox': bbox})
            result['files_indexed'] = indexed
            self._progress(10, "Campionamento della nuvola per l'anteprima…", force=True)
            overview = sample_overview(files=indexed, transformers=self._las_transformers, excluded=excluded,
                                       chunk_size=self.low_ram_chunk_size, cancel=self._cancel)
        else:
            cloud = load_point_cloud_ram(
                filepaths, self._las_transformers, excluded, self.low_ram_chunk_size,
                progress=lambda f: self._progress(f * 85.0, f"Lettura punti: {f * 100:.0f}%"), cancel=self._cancel)
            self._progress(87, f"Costruzione indice spaziale su {len(cloud):,} punti…".replace(',', '.'), force=True)
            tree = cKDTree(np.ascontiguousarray(cloud[:, :2]), balanced_tree=False, compact_nodes=False)
            overview = sample_overview(point_cloud=cloud)
            result.update(point_cloud=cloud, kdtree=tree)
        result['overview'] = overview
        result['elapsed'] = time.perf_counter() - started
        return result

    def _on_point_cloud_loaded(self, result):
        self.loaded_low_ram = result['low_ram']
        self.loaded_excluded_classes = result['excluded']
        if result['low_ram']:
            self.las_files_indexed = result['files_indexed']
            self._log(f"Modalità Low RAM: indicizzati {len(self.las_files_indexed)} file in "
                      f"{result['elapsed']:.1f} s.", 'success')
        else:
            self.point_cloud = result['point_cloud']
            self.kdtree = result['kdtree']
            self._log(f"Nuvola caricata: {len(self.point_cloud):,} punti in {result['elapsed']:.1f} s."
                      .replace(',', '.'), 'success')
        overview = result['overview']
        self.pc_overview_data = overview
        self.intensity_auto_range = robust_intensity_range(overview[:, 3]) if len(overview) else None
        if self.intensity_auto_range:
            self._log(f"Scala intensità automatica: {self.intensity_auto_range[0]:.0f} – "
                      f"{self.intensity_auto_range[1]:.0f}.")
        if result['compatibility_error']:
            self._log("Nuvola caricata, ma non compatibile con la traiettoria: " + result['compatibility_error'],
                      'warning')
            messagebox.showwarning("Compatibilità CRS", "Nuvola caricata, ma non compatibile con la traiettoria:\n\n"
                                   + result['compatibility_error'] +
                                   "\n\nSelezionare il fuso corretto e usare «Riproietta».")
        if self.trajectory_data is None:
            self._log("Point cloud pronta. Caricare una traiettoria oppure usare «Calcola traiettoria dal LAS».")
        if result['internal']:
            self._reset_profiles()
            epsg = result['forced'].to_epsg() if result['forced'] is not None else None
            self.reproject_progress_var.set(f"Nuvola di lavoro riproiettata in EPSG:{epsg}. Pronta per l'estrazione.")
            messagebox.showinfo("Riproiezione completata",
                                f"La nuvola attiva è ora in EPSG:{epsg}.\n"
                                "La traiettoria non è stata trasformata ed è stata associata al fuso scelto.")
        self._redraw_map()
        self._update_profile_nav()
        self._update_info_bar()
        if self.selected_profile_index is not None:
            self._show_profile(self.selected_profile_index)

    def _start_reproject_point_cloud(self):
        """Riproietta la nuvola di lavoro nel software, senza esportare file."""
        if self._busy:
            return
        if not self.point_cloud_source_files:
            messagebox.showwarning("Riproiezione", "Carica prima uno o più file LAS/LAZ.")
            return
        if CRS is None or Transformer is None:
            messagebox.showerror("Riproiezione", "Per la riproiezione installare pyproj: pip install pyproj")
            return
        target_crs = self._selected_utm_crs()
        for source_path in self.point_cloud_source_files:
            source_crs = self._las_crs_by_path.get(source_path)
            if source_crs is None:
                try:
                    with open_las(source_path) as reader:
                        source_crs = reader.header.parse_crs()
                except Exception:
                    source_crs = None
            if source_crs is None:
                messagebox.showerror("Riproiezione",
                                     f"CRS sorgente assente in {os.path.basename(source_path)}. Operazione annullata.")
                return
        self.export_point_cloud_crs = target_crs
        self.export_point_cloud_target_epsg = int(target_crs.to_epsg())
        self.reproject_progress_var.set(f"Riproiezione interna verso EPSG:{self.export_point_cloud_target_epsg}…")
        self._clear_point_cloud()
        self._run_task("Riproiezione nuvola", self._task_load_point_cloud, list(self.point_cloud_source_files),
                       self.low_ram_mode.get(), self.loaded_excluded_classes, target_crs, True,
                       on_success=self._on_point_cloud_loaded)

    def _start_export_point_cloud(self):
        """Esporta la nuvola; la riproiezione è applicata solo se configurata."""
        if self._busy:
            return
        if not self.point_cloud_source_files:
            messagebox.showwarning("Esportazione", "Carica prima uno o più file LAS/LAZ.")
            return
        output_dir = filedialog.askdirectory(title="Cartella di esportazione della nuvola",
                                             initialdir=self._last_dirs.get('export') or None)
        if not output_dir:
            return
        self._last_dirs['export'] = output_dir
        self._run_task("Esportazione nuvola", self._task_export_point_cloud, list(self.point_cloud_source_files),
                       output_dir, self.export_point_cloud_crs, on_success=self._on_point_cloud_exported)

    def _task_export_point_cloud(self, filepaths, output_dir, target_crs):
        """Copia i file se non riproiettati, altrimenti li trasforma a blocchi."""
        total_files = len(filepaths)
        for number, source_path in enumerate(filepaths, start=1):
            _check_cancel(self._cancel)
            stem = os.path.splitext(os.path.basename(source_path))[0]
            if target_crs is None:
                ext = os.path.splitext(source_path)[1].lower()
                shutil.copy2(source_path, os.path.join(output_dir, f"{stem}_export{ext}"))
                self._progress(number * 100.0 / total_files, f"Esportazione {number}/{total_files}")
                continue
            target_epsg = int(target_crs.to_epsg())
            with open_las(source_path) as reader:
                try:
                    source_crs = reader.header.parse_crs()
                except Exception:
                    source_crs = None
                source_crs = source_crs or self._las_crs_by_path.get(source_path)
                if source_crs is None:
                    raise ValueError(f"CRS sorgente assente in {os.path.basename(source_path)}")
                transformer = Transformer.from_crs(source_crs, target_crs, always_xy=True)
                bounds = [reader.header.x_min, reader.header.y_min, reader.header.x_max, reader.header.y_max]
                left, bottom, _right, _top = transformer.transform_bounds(*bounds, densify_pts=21)
                header = copy.deepcopy(reader.header)
                header.scales = np.asarray([0.001, 0.001, max(float(reader.header.scales[2]), 0.001)])
                header.offsets = np.asarray([np.floor(left), np.floor(bottom), float(reader.header.offsets[2])])
                try:
                    header.add_crs(target_crs, keep_compatibility=True)
                except TypeError:
                    header.add_crs(target_crs)
                output_path = os.path.join(output_dir, f"{stem}_EPSG{target_epsg}.las")
                point_total = max(1, int(reader.header.point_count))
                processed = 0
                with laspy.open(output_path, mode='w', header=header) as writer:
                    for chunk in reader.chunk_iterator(self.low_ram_chunk_size):
                        _check_cancel(self._cancel)
                        x, y, z = transformer.transform(chunk.x, chunk.y, chunk.z)
                        out_chunk = laspy.ScaleAwarePointRecord(chunk.array.copy(), header.point_format,
                                                                header.scales, header.offsets)
                        out_chunk.x = x
                        out_chunk.y = y
                        out_chunk.z = z
                        writer.write_points(out_chunk)
                        processed += len(chunk)
                        overall = ((number - 1) + processed / point_total) * 100.0 / total_files
                        self._progress(overall, f"Esportazione {number}/{total_files}: {os.path.basename(source_path)} "
                                                f"{processed * 100.0 / point_total:.0f}%")
        return output_dir, total_files, target_crs

    def _on_point_cloud_exported(self, payload):
        output_dir, count, target_crs = payload
        suffix = f" riproiettati in EPSG:{target_crs.to_epsg()}" if target_crs is not None else " nel CRS originale"
        self.reproject_progress_var.set(f"Completato: {count} file esportati{suffix}")
        self._log(f"Esportati {count} file{suffix} in {output_dir}.", 'success')
        if messagebox.askyesno("Esportazione completata", f"Esportati {count} file in:\n{output_dir}\n\n"
                               "Aprire la cartella?"):
            open_folder(output_dir)

    def _start_generate_las_axis(self):
        """Calcolo dell'asse dal LAS, solo su richiesta."""
        if self._busy:
            return
        if self.pc_overview_data is None or len(self.pc_overview_data) == 0:
            messagebox.showwarning("Dati mancanti", "Carica prima uno o più file LAS/LAZ.")
            return
        values = self._validate(['interval'])
        if values is None:
            return
        self._run_task("Calcolo asse dal LAS", axis_from_point_sample, self.pc_overview_data, values['interval'],
                       on_success=self._on_axis_ready, cancellable=False)

    def _on_axis_ready(self, payload):
        axis, info = payload
        self.trajectory_data = axis
        self.trajectory_source = 'LAS_ONLY'
        self.trajectory_crs = self.point_cloud_crs
        self.crs_geometry_compatible = True
        self.traj_path_var.set("(asse calcolato dal LAS)")
        self._reset_profiles()
        self._log(f"Modalità LAS-only: asse curvilineo con {info['nodes']} nodi, sviluppo {info['development']:.1f} m, "
                  f"sinuosità {info['sinuosity']:.2f}, cella {info['cell']:.1f} m, "
                  f"CRS {self._crs_label(self.point_cloud_crs)}.", 'success')
        self._log("Controllare visivamente l'asse rosso sulla mappa prima dell'estrazione completa.")
        self._draw_profile_placeholder("Visualizza l'anteprima delle sezioni (F5)")
        self._redraw_map()
        self._update_profile_nav()
        self._update_info_bar()

    def _select_output_dir(self):
        dirpath = filedialog.askdirectory(title="Seleziona la cartella di destinazione",
                                          initialdir=self.out_dir_var.get().strip() or self._last_dirs.get('output') or None)
        if dirpath:
            self.out_dir_var.set(dirpath)
            self._last_dirs['output'] = dirpath
            self._log(f"Cartella di destinazione: {dirpath}")
            return dirpath
        return None

    def _output_dir(self):
        """Cartella di destinazione valida (creata su conferma), oppure None."""
        path = self.out_dir_var.get().strip()
        if path and os.path.isdir(path):
            return path
        if path:
            if messagebox.askyesno("Cartella di destinazione", f"La cartella non esiste:\n{path}\n\nCrearla?"):
                try:
                    os.makedirs(path, exist_ok=True)
                    return path
                except OSError as exc:
                    messagebox.showerror("Cartella di destinazione", f"Impossibile crearla:\n{exc}")
            return None
        return self._select_output_dir()

    # ------------------------------------------------------------------ mappa e sezioni
    def _reset_profiles(self):
        """Azzera sezioni e selezione (solo dati: sicuro anche dai thread di lavoro)."""
        self.profiles = []
        self.profile_collection = None
        self.selected_profile_index = None
        self._profiles_generation += 1

    def _intensity_limits(self):
        mode = self.intensity_mode_var.get()
        fixed = {'Fissa 0-100': (0.0, 100.0), 'Fissa 0-255': (0.0, 255.0), 'Fissa 0-65535': (0.0, 65535.0)}
        if mode in fixed:
            return fixed[mode]
        return self.intensity_auto_range or (0.0, 100.0)

    def _update_previews(self, event=None):
        self._redraw_map(keep_view=True)
        self._replot_current_profile()

    def _redraw_map(self, keep_view=False):
        ax = self.ax_map
        limits = (ax.get_xlim(), ax.get_ylim()) if keep_view and ax.has_data() else None
        self._selected_annotation = None
        ax.clear()
        bg_color = self.preview_bg_color_var.get()
        self.fig_map.patch.set_facecolor(bg_color)
        ax.set_facecolor(bg_color)
        if self.show_pc_on_map.get() and self.pc_overview_data is not None and len(self.pc_overview_data) > 0:
            points = self.pc_overview_data
            if self.color_by_intensity.get() and points.shape[1] > 3:
                vmin, vmax = self._intensity_limits()
                ax.scatter(points[:, 0], points[:, 1], s=0.3, c=points[:, 3], cmap=self.colormap_var.get(),
                           vmin=vmin, vmax=vmax, zorder=1, rasterized=True, edgecolors='none')
            else:
                ax.scatter(points[:, 0], points[:, 1], s=0.3, c='darkgray', zorder=1, rasterized=True,
                           edgecolors='none')
        if self.trajectory_data is not None:
            x, y = self.trajectory_data[:, 0], self.trajectory_data[:, 1]
            ax.plot(x, y, 'r-', label=("Asse automatico LAS" if self.trajectory_source == 'LAS_ONLY'
                                       else "Traiettoria"), zorder=3)
            ax.scatter(x[0], y[0], c='green', s=50, zorder=5, label="Inizio")
            ax.scatter(x[-1], y[-1], c='black', s=50, zorder=5, label="Fine")
            ax.legend(loc='best', fontsize=8)
        if self.profiles:
            segments = [(p['start_point_2d'], p['end_point_2d']) for p in self.profiles]
            self.profile_collection = LineCollection(segments, picker=5, zorder=4)
            ax.add_collection(self.profile_collection)
            self._style_profile_collection(draw=False)
        else:
            self.profile_collection = None
        ax.set_aspect('equal', adjustable='box')
        ax.axis('off')
        if limits is not None:
            ax.set_xlim(*limits[0])
            ax.set_ylim(*limits[1])
        self.canvas_map.draw_idle()

    def _style_profile_collection(self, draw=True):
        if self.profile_collection is None:
            return
        n = len(self.profiles)
        colors = np.tile(np.array([[0.0, 0.0, 1.0, 0.7]]), (n, 1))
        widths = np.ones(n)
        selected = self.selected_profile_index
        if self._selected_annotation is not None:
            try:
                self._selected_annotation.remove()
            except (ValueError, AttributeError):
                pass
            self._selected_annotation = None
        if selected is not None and 0 <= selected < n:
            colors[selected] = (1.0, 0.55, 0.0, 1.0)
            widths[selected] = 2.5
            end = self.profiles[selected]['end_point_2d']
            self._selected_annotation = self.ax_map.annotate(
                f"{selected + 1}", xy=(end[0], end[1]), xytext=(4, 4), textcoords='offset points',
                color='darkorange', fontsize=9, fontweight='bold', zorder=6)
        self.profile_collection.set_color(colors)
        self.profile_collection.set_linewidths(widths)
        if draw:
            self.canvas_map.draw_idle()

    def _preview_profiles(self):
        if self._busy:
            return
        if self.trajectory_data is None:
            messagebox.showwarning("Dati mancanti",
                                   "Carica una traiettoria oppure carica il LAS e calcola l'asse automatico.")
            return
        values = self._validate(['interval', 'width'])
        if values is None:
            return
        self._reset_profiles()
        self.profiles = compute_profile_positions(self.trajectory_data, values['interval'], values['width'])
        self._draw_profile_placeholder("Seleziona una sezione sulla mappa (oppure usa ◀ ▶)")
        self._redraw_map()
        self._update_profile_nav()
        self._update_info_bar()
        if self.profiles:
            last = self.profiles[-1]['chainage']
            self._log(f"Visualizzate {len(self.profiles)} sezioni (progressiva {values['interval']:g} – {last:.1f} m).")
        else:
            self._log("Nessuna sezione: la traiettoria è più corta dell'intervallo impostato.", 'warning')

    def _on_pick(self, event):
        if self.profile_collection is None or event.artist is not self.profile_collection:
            return
        if getattr(self.map_toolbar, 'mode', ''):
            return  # zoom o spostamento attivi: il clic non seleziona
        candidates = np.asarray(getattr(event, 'ind', []), dtype=int)
        if candidates.size == 0:
            return
        index = int(candidates[0])
        mouse = event.mouseevent
        if candidates.size > 1 and mouse.xdata is not None and mouse.ydata is not None:
            point = np.array([mouse.xdata, mouse.ydata])
            best = np.inf
            for i in candidates:
                a = np.asarray(self.profiles[i]['start_point_2d'])
                b = np.asarray(self.profiles[i]['end_point_2d'])
                ab = b - a
                t = np.clip(np.dot(point - a, ab) / max(np.dot(ab, ab), 1e-12), 0.0, 1.0)
                distance = np.linalg.norm(point - (a + t * ab))
                if distance < best:
                    best, index = distance, int(i)
        self._show_profile(index)

    def _update_profile_nav(self):
        n = len(self.profiles)
        try:
            self.profile_spin.config(to=max(1, n))
            self.profile_count_label.config(text=f"di {n}")
            state = 'normal' if n and not self._busy else 'disabled'
            for widget in (self.prev_button, self.next_button, self.profile_spin):
                widget.config(state=state)
            can_save = self.selected_profile_index is not None and not self._busy
            self.save_single_button.config(state='normal' if can_save else 'disabled')
        except (AttributeError, tk.TclError):
            pass  # la scheda non è ancora stata costruita
        if self.selected_profile_index is None:
            self.profile_nav_var.set('')

    def _step_profile(self, step):
        if not self.profiles:
            return
        if self.selected_profile_index is None:
            target = 0 if step > 0 else len(self.profiles) - 1
        else:
            target = self.selected_profile_index + step
        self._show_profile(int(np.clip(target, 0, len(self.profiles) - 1)))

    def _on_profile_spin(self):
        try:
            number = parse_int(self.profile_nav_var.get())
        except ValueError:
            return
        if self.profiles:
            self._show_profile(int(np.clip(number - 1, 0, len(self.profiles) - 1)))

    def _show_profile(self, index):
        if not self.profiles or not 0 <= index < len(self.profiles):
            return
        self.selected_profile_index = index
        self.profile_nav_var.set(str(index + 1))
        self._style_profile_collection()
        self._update_profile_nav()
        profile = self.profiles[index]
        if self.point_cloud is None and not self.las_files_indexed:
            self._draw_profile_placeholder("Carica una nuvola di punti per vedere il profilo")
            self.profile_info_var.set(f"Progressiva {profile['chainage']:.2f} m")
            return
        if self._busy:
            self._set_status("Anteprima disponibile al termine dell'operazione in corso.", 'warning')
            return
        values = self._validate(['width', 'thickness'])
        if values is None:
            return
        params = (values['width'], values['thickness'])
        cached = profile.get('profile_data_transformed')
        if cached is not None and profile.get('profile_data_params') == params:
            self._plot_profile_data(cached, index)
            return
        self.profile_info_var.set(f"Progressiva {profile['chainage']:.2f} m · estrazione punti…")
        self._request_preview(index, params[0], params[1])

    def _request_preview(self, index, width, thickness):
        """Anteprima in background: con richieste rapide viene calcolata solo l'ultima."""
        request = (index, width, thickness, self._profiles_generation, self.profiles, self.point_cloud,
                   self.kdtree, list(self.las_files_indexed), dict(self._las_transformers),
                   self.loaded_excluded_classes)
        with self._preview_lock:
            self._preview_pending = request
            if self._preview_running:
                return
            self._preview_running = True
        threading.Thread(target=self._preview_worker, name="Anteprima profilo", daemon=True).start()

    def _preview_worker(self):
        while True:
            with self._preview_lock:
                request = self._preview_pending
                self._preview_pending = None
                if request is None:
                    self._preview_running = False
                    return
            index, width, thickness, generation, profiles, cloud, tree, files, transformers, excluded = request
            try:
                if cloud is not None:
                    data = extract_profiles_ram(cloud, tree, profiles, [index], width, thickness)[index]
                else:
                    parts = []
                    extract_profiles_low_ram(files, profiles, [index], width, thickness,
                                             lambda _i, d: parts.append(d), transformers=transformers,
                                             excluded=excluded, chunk_size=self.low_ram_chunk_size)
                    data = np.concatenate(parts, axis=0) if parts else EMPTY_PROFILE
                self._post(self._preview_ready, index, width, thickness, generation, data)
            except Exception as exc:
                LOGGER.exception("Anteprima profilo")
                self._log_async(f"Anteprima del profilo {index + 1} non riuscita: {exc}", 'error')

    def _preview_ready(self, index, width, thickness, generation, data):
        if generation != self._profiles_generation or index >= len(self.profiles):
            return
        profile = self.profiles[index]
        profile['profile_data_transformed'] = data
        profile['profile_data_params'] = (width, thickness)
        if index == self.selected_profile_index:
            self._plot_profile_data(data, index)

    def _replot_current_profile(self):
        index = self.selected_profile_index
        if index is None or index >= len(self.profiles):
            return
        data = self.profiles[index].get('profile_data_transformed')
        if data is not None:
            self._plot_profile_data(data, index)

    def _draw_profile_placeholder(self, text):
        ax = self.ax_profile
        ax.clear()
        bg = self.preview_bg_color_var.get()
        self.fig_profile.patch.set_facecolor(bg)
        ax.set_facecolor(bg)
        ax.axis('off')
        ax.text(0.5, 0.5, text, ha='center', va='center', transform=ax.transAxes,
                color='white' if bg == 'black' else '#5f6368', fontsize=10)
        self.canvas_profile.draw_idle()
        self.profile_info_var.set("Nessun profilo selezionato" if self.selected_profile_index is None
                                  else self.profile_info_var.get())

    def _plot_profile_data(self, profile_data, profile_index):
        ax = self.ax_profile
        ax.clear()
        bg_color = self.preview_bg_color_var.get()
        text_color = 'white' if bg_color == 'black' else 'black'
        self.fig_profile.patch.set_facecolor(bg_color)
        ax.set_facecolor(bg_color)
        count = int(profile_data.shape[0]) if profile_data.ndim == 2 else 0
        if count:
            try:
                point_size = parse_float(self.preview_point_size_var.get())
            except ValueError:
                point_size = 0.1
            if self.color_by_intensity.get():
                vmin, vmax = self._intensity_limits()
                ax.scatter(profile_data[:, 0], profile_data[:, 1], s=point_size, c=profile_data[:, 2],
                           cmap=self.colormap_var.get(), vmin=vmin, vmax=vmax, edgecolors='none')
            else:
                ax.scatter(profile_data[:, 0], profile_data[:, 1], s=point_size,
                           c=self.preview_point_color_var.get(), edgecolors='none')
        else:
            ax.text(0.5, 0.5, "Nessun punto nella sezione", ha='center', va='center', transform=ax.transAxes,
                    color=text_color)
        try:
            width = parse_float(self.width_var.get())
            ax.set_xlim(-width / 2.0, width / 2.0)
        except ValueError:
            pass
        if count:
            ax.set_aspect('equal', adjustable='box')  # scala 1:1 con estensione fissa ±larghezza/2
        if self.preview_axes_var.get():
            ax.grid(True, alpha=0.3)
            ax.axvline(0.0, color='red', lw=0.8, ls='--')
            ax.tick_params(colors=text_color, labelsize=8)
            ax.set_xlabel("Distanza dall'asse [m]", color=text_color, fontsize=9)
            ax.set_ylabel("Quota [m]", color=text_color, fontsize=9)
        else:
            ax.axis('off')
        profile = self.profiles[profile_index]
        self.profile_info_var.set(f"Progressiva {profile['chainage']:.2f} m · {count:,} punti".replace(',', '.'))
        self.fig_profile.tight_layout()
        self.canvas_profile.draw_idle()

    def _save_single_profile(self):
        """Salva l'immagine del profilo visualizzato."""
        if self.selected_profile_index is None:
            messagebox.showwarning("Nessun profilo", "Clicca prima su una sezione nella mappa.")
            return
        out_dir = self._output_dir()
        if not out_dir:
            return
        index = self.selected_profile_index
        image_format = self.image_format_var.get()
        filepath = filedialog.asksaveasfilename(
            initialdir=out_dir, initialfile=f"profilo_{index + 1:04d}{image_format}", defaultextension=image_format,
            filetypes=[("JPEG", "*.jpg"), ("PNG", "*.png"), ("TIFF", "*.tif"), ("PDF", "*.pdf"), ("SVG", "*.svg"),
                       ("Tutti i file", "*.*")])
        if not filepath:
            return
        try:
            self.fig_profile.savefig(filepath, dpi=int(self.dpi_var.get()), bbox_inches='tight', pad_inches=0.05,
                                     facecolor=self.fig_profile.get_facecolor())
            self._log(f"Profilo {index + 1} salvato in {os.path.basename(filepath)}.", 'success')
        except Exception as exc:
            messagebox.showerror("Errore salvataggio", f"Impossibile salvare il file:\n{exc}")
            self._log(f"Errore durante il salvataggio: {exc}", 'error')

    # ------------------------------------------------------------------ estrazione
    def _route_reference(self):
        def token(value):
            return re.sub(r"[^A-Za-z0-9._+-]+", "_", str(value).strip()).strip("_.")
        road, km0, km1 = token(self.road_name_var.get()), token(self.km_start_var.get()), token(self.km_end_var.get())
        parts = [p for p in (road, ("KM_" + km0) if km0 else "", km1) if p]
        return "_".join(parts)

    def _route_fields(self):
        return {"nome_strada": self.road_name_var.get().strip(),
                "km_iniziale": self.km_start_var.get().strip(),
                "km_finale": self.km_end_var.get().strip()}

    def _parse_profile_range(self):
        n = len(self.profiles)
        start, end = self.profile_range_start.get().strip(), self.profile_range_end.get().strip()
        try:
            first = parse_int(start) if start else 1
            last = parse_int(end) if end else n
        except ValueError:
            raise ValueError("Gli estremi dell'intervallo devono essere numeri interi.") from None
        if not 1 <= first <= last <= n:
            raise ValueError(f"Inserire un intervallo valido tra 1 e {n}.")
        return list(range(first - 1, last))

    def _start_extract_and_save_all(self):
        if self._busy:
            return
        if not self.profiles:
            messagebox.showwarning("Azione richiesta", "Prima visualizza l'anteprima delle sezioni (F5).")
            return
        if self.point_cloud is None and not self.las_files_indexed:
            messagebox.showwarning("Dati mancanti", "Carica prima una nuvola di punti.")
            return
        names = ['width', 'thickness'] + (['output_point_size'] if self.export_type_var.get() == 'Immagine' else [])
        values = self._validate(names)
        if values is None:
            return
        try:
            indices = self._parse_profile_range()
        except ValueError as exc:
            messagebox.showerror("Intervallo non valido", str(exc))
            return
        out_dir = self._output_dir()
        if not out_dir:
            return
        options = {
            "export_type": self.export_type_var.get(),
            "use_color": self.color_by_intensity.get(),
            "colormap": self.colormap_var.get(),
            "image_format": self.image_format_var.get(),
            "generate_report": self.generate_report_var.get(),
            "report_format": self.report_format_var.get(),
            "report_delimiter": self.report_delimiter_var.get(),
            "point_size": values.get('output_point_size', 0.1),
            "dpi": int(self.dpi_var.get()),
            "bg_color": self.output_bg_color_var.get(),
            "point_color": self.output_point_color_var.get(),
            "intensity_limits": self._intensity_limits(),
            "title": self.image_title_var.get(),
            "show_axes": self.image_axes_var.get(),
            "route_fields": self._route_fields(),
            "route_reference": self._route_reference(),
            "parallel": True,
            "thickness": values['thickness'],
            "also_las": self.also_las_var.get(),
            "crs_label": self._session_crs_text(),
            "timestamp": time.strftime('%Y-%m-%d %H:%M:%S'),
        }
        self._run_task("Estrazione profili", self._task_extract, options, indices, values['width'],
                       values['thickness'], out_dir, on_success=self._on_extract_done)

    def _task_extract(self, options, indices, width, thickness, out_dir):
        started = time.perf_counter()
        total = len(indices)
        profiles = self.profiles
        cache_params = (width, thickness)
        rows = []

        def add_row(idx, count):
            p = profiles[idx]
            origin = p['origin']
            rows.append({'profilo': idx + 1, 'origine_x': origin[0], 'origine_y': origin[1], 'origine_z': origin[2],
                         'punti': int(count), 'progressiva_m': p['chainage'], 'azimut_gradi': p['azimuth_deg'],
                         'inizio_x': p['start_point_2d'][0], 'inizio_y': p['start_point_2d'][1],
                         'fine_x': p['end_point_2d'][0], 'fine_y': p['end_point_2d'][1]})

        with ProfileWriter(out_dir, options, width, profiles, total, cancel=self._cancel) as writer:
            self._log_async(f"Esportazione «{options['export_type']}» di {total} profili (scrittura: {writer.mode}).")
            if self.point_cloud is None:
                with tempfile.TemporaryDirectory(prefix="profili_v22_") as temp_dir:
                    sink = SpoolSink(temp_dir)
                    try:
                        extract_profiles_low_ram(
                            self.las_files_indexed, profiles, indices, width, thickness, sink,
                            transformers=self._las_transformers, excluded=self.loaded_excluded_classes,
                            chunk_size=self.low_ram_chunk_size, cancel=self._cancel,
                            progress=lambda f: self._progress(f * 70.0, f"Lettura nuvola: {f * 100:.0f}%"))
                    finally:
                        sink.close()
                    for order, idx in enumerate(indices, start=1):
                        _check_cancel(self._cancel)
                        data = sink.read(idx)
                        writer.write(idx, data)
                        add_row(idx, len(data))
                        self._progress(70.0 + order * 30.0 / total, f"Salvataggio profili: {order}/{total}")
            else:
                cloud, tree = self.point_cloud, self.kdtree
                batch = max(1, int(self.ram_profile_batch_size))
                for first in range(0, total, batch):
                    _check_cancel(self._cancel)
                    chunk = indices[first:first + batch]
                    data_by_idx, missing = {}, []
                    for idx in chunk:
                        cached = profiles[idx].get('profile_data_transformed')
                        if cached is not None and profiles[idx].get('profile_data_params') == cache_params:
                            data_by_idx[idx] = cached
                        else:
                            missing.append(idx)
                    if missing:
                        data_by_idx.update(extract_profiles_ram(cloud, tree, profiles, missing, width, thickness))
                    for idx in chunk:
                        data = data_by_idx.pop(idx, EMPTY_PROFILE)
                        writer.write(idx, data)
                        add_row(idx, len(data))
                    done = min(first + batch, total)
                    self._progress(done * 100.0 / total, f"Estrazione e salvataggio: {done}/{total}")
            self._progress(99.0, "Completamento della scrittura…", force=True)
        report = None
        if options['generate_report'] and rows:
            self._add_wgs84_to_rows(rows, self.point_cloud_crs or self.trajectory_crs)
            report = self._write_coordinate_report(options, rows, out_dir)
        return {'total': total, 'written': writer.written, 'empty': sum(1 for r in rows if r['punti'] == 0),
                'out_dir': out_dir, 'elapsed': time.perf_counter() - started, 'mode': writer.mode,
                'report': report, 'export_type': options['export_type'], 'also_las': options.get('also_las')}

    def _add_wgs84_to_rows(self, rows, crs):
        """Longitudine/latitudine WGS84 dell'origine di ogni sezione e CRS di lavoro."""
        label = self._crs_label(crs) if crs is not None else ""
        lon = lat = None
        if crs is not None and CRS is not None and Transformer is not None and rows:
            try:
                to_wgs84 = Transformer.from_crs(crs, CRS.from_epsg(4326), always_xy=True)
                lon, lat = to_wgs84.transform(np.array([r['origine_x'] for r in rows], dtype=float),
                                              np.array([r['origine_y'] for r in rows], dtype=float))
            except Exception as exc:
                LOGGER.warning("Conversione WGS84 del report non riuscita: %s", exc)
                lon = lat = None
        for k, row in enumerate(rows):
            row['longitudine_wgs84'] = float(lon[k]) if lon is not None else np.nan
            row['latitudine_wgs84'] = float(lat[k]) if lat is not None else np.nan
            row['crs'] = label

    @staticmethod
    def _write_coordinate_report(options, rows, out_dir):
        delimiter = '\t' if options['report_delimiter'] == 'Tab' else options['report_delimiter']
        decimal = '.' if delimiter == ',' else ','  # virgola decimale e separatore coincidenti = CSV illeggibile
        route = options['route_fields']
        columns = list(route) + ['profilo', 'origine_x', 'origine_y', 'origine_z', 'punti', 'progressiva_m',
                                 'azimut_gradi', 'inizio_x', 'inizio_y', 'fine_x', 'fine_y',
                                 'longitudine_wgs84', 'latitudine_wgs84', 'crs']
        prefix = (options['route_reference'] + "_") if options['route_reference'] else ""
        path = os.path.join(out_dir, prefix + 'report_coordinate' + options['report_format'])
        _pd().DataFrame([{**route, **row} for row in rows], columns=columns).to_csv(
            path, index=False, sep=delimiter, decimal=decimal)
        return path

    def _on_extract_done(self, summary):
        text = (f"Salvati {summary['written']} profili su {summary['total']} in {summary['elapsed']:.1f} s "
                f"(scrittura: {summary['mode']}).")
        if summary['empty']:
            text += f" {summary['empty']} sezioni senza punti non sono state salvate."
        self._log(text, 'success')
        if summary['report']:
            self._log(f"Report coordinate: {summary['report']}")
        if summary['export_type'] in ('Dati Geometrici (DXF)', 'Dati Geometrici (LAS)') or summary.get('also_las'):
            if messagebox.askyesno("Estrazione completata",
                                   text + f"\n\nCartella: {summary['out_dir']}\n\n"
                                   "Calcolare ora le altezze libere su queste sezioni?"):
                self._use_extraction_output_for_clearance(show_tab=True)
                self._calculate_clearances()
            return
        if messagebox.askyesno("Estrazione completata", text + f"\n\nCartella: {summary['out_dir']}\n\n"
                               "Aprire la cartella di destinazione?"):
            open_folder(summary['out_dir'])

    def _export_plan_dxf(self):
        if self._busy:
            return
        if not self.profiles or self.trajectory_data is None:
            messagebox.showwarning("Planimetria", "Prima visualizza l'anteprima delle sezioni (F5).")
            return
        prefix = (self._route_reference() + "_") if self._route_reference() else ""
        path = filedialog.asksaveasfilename(
            title="Esporta planimetria sezioni", defaultextension=".dxf", filetypes=[("DXF", "*.dxf")],
            initialdir=self.out_dir_var.get().strip() or self._last_dirs.get('output') or None,
            initialfile=prefix + "planimetria_sezioni.dxf")
        if not path:
            return
        try:
            write_plan_dxf(path, self.trajectory_data, self.profiles)
        except Exception as exc:
            messagebox.showerror("Planimetria", f"Impossibile salvare il DXF:\n{exc}")
            return
        self._log(f"Planimetria con {len(self.profiles)} sezioni salvata in {path}.", 'success')

    # ================================================================== SCHEDA ALTEZZE LIBERE
    CLEARANCE_FIELDS = {
        # nome: (etichetta, specifica)
        'cl_xmin': ("Limite ricerca SX [m]:", {}),
        'cl_xmax': ("Limite ricerca DX [m]:", {}),
        'cl_seed_halfwidth': ("Semilarghezza seed [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_cell_width': ("Cella trasversale [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_percentile': ("Percentile superficie:", {'min': 0.0, 'max': 100.0}),
        'cl_tolerance': ("Tolleranza RANSAC [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_max_step': ("Salto quota max [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_max_slope': ("Pendenza locale max:", {'min': 0.0, 'min_incl': False}),
        'cl_model_tolerance': ("Residuo modello max [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_gap_cells': ("Celle vuote ammesse:", {'kind': 'int', 'min': 0}),
        'cl_vehicle_width': ("Larghezza mezzo [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_lateral_margin': ("Margine per lato [m]:", {'min': 0.0}),
        'cl_center_step': ("Passo traslazione [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_hmin': ("H ricerca min [m]:", {'min': 0.0}),
        'cl_hmax': ("H ricerca max [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_obstacle_bin': ("Bin ostacoli [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_min_points': ("Punti minimi/bin (v22):", {'kind': 'int', 'min': 1}),
        'cl_persistence': ("Persistenza sezioni:", {'kind': 'int', 'min': 1}),
        'cl_persistence_tolerance': ("Tolleranza H persist. [m]:", {'min': 0.0}),
        'cl_bridge_max_gap': ("Buco max [m]:", {'min': 0.0}),
        'cl_bridge_max_dz': ("Dislivello max [m]:", {'min': 0.0}),
        'cl_curb_step': ("Gradino cordolo [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_roughness_max': ("Rugosità max [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_max_empty_gap': ("Vuoto max senza punti [m]:", {'min': 0.0}),
        'cl_max_occlusion': ("Occlusione max veicoli [m]:", {'min': 0.0}),
        'cl_marking_max': ("Segnaletica max [m]:", {'min': 0.0}),
        'cl_intensity_k': ("Tolleranza intensità (×MAD):", {'min': 0.0, 'min_incl': False}),
        'cl_barrier_max_height': ("Altezza max barriere [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_cluster_radius': ("Raggio oggetti [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_cluster_min_points': ("Punti minimi per oggetto:", {'kind': 'int', 'min': 1}),
        'cl_vehicle_max_height': ("Altezza max veicoli esclusi [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_vehicle_max_width': ("Largh. max veicoli esclusi [m]:", {'min': 0.0, 'min_incl': False}),
        'cl_required_height': ("Altezza del mezzo [m]:", {'min': 0.0}),
        'cl_vertical_margin': ("Franco verticale [m]:", {'min': 0.0}),
        'cl_plot_xmin': ("Asse X min [m]:", {}),
        'cl_plot_xmax': ("Asse X max [m]:", {}),
        'cl_plot_y_offset': ("Offset verticale ± [m]:", {'min': 0.0, 'min_incl': False}),
    }

    def _cl_entry(self, parent, name):
        label, spec = self.CLEARANCE_FIELDS[name]
        return self._param_entry(parent, label, getattr(self, name + '_var'), name=name, spec=spec)

    def _build_clearance_tab(self, parent):
        paned = ttk.PanedWindow(parent, orient=tk.HORIZONTAL)
        paned.pack(fill=tk.BOTH, expand=True)
        panel = ScrollableFrame(paned, width=450)
        self._register_scroll_panel(panel)
        paned.add(panel, weight=0)
        display = ttk.Frame(paned, padding=8)
        paned.add(display, weight=1)
        controls = panel.inner

        files = ttk.LabelFrame(controls, text="1. Sezioni (DXF, LAS, CSV)", padding=8)
        files.pack(fill=tk.X, pady=(0, 8))
        self._path_row(files, "Cartella input:", self.cl_input_var, self._choose_cl_input, readonly=False,
                       tooltip="Cartella con le sezioni esportate: LAS (con intensità, consigliato), CSV o DXF. "
                               "Se per una sezione ci sono più formati viene usato il LAS.")
        self._path_row(files, "Cartella output:", self.cl_output_var, self._choose_cl_output, readonly=False,
                       tooltip="Cartella in cui salvare riepilogo, KML e grafici.")
        self._button(files, "Usa le sezioni DXF estratte", lambda: self._use_extraction_output_for_clearance(),
                     tooltip="Imposta come input la cartella di destinazione della scheda Estrazione.",
                     fill=tk.X, pady=(6, 4))
        self._param_entry(files, "Nome strada:", self.road_name_var, name='road_name')
        self._param_entry(files, "Km iniziale:", self.km_start_var)
        self._param_entry(files, "Km finale:", self.km_end_var)

        road = ttk.LabelFrame(controls, text="2. Piano viabile", padding=8)
        road.pack(fill=tk.X, pady=(0, 8))
        self._combo(road, "Metodo:", self.cl_detection_mode_var, ROAD_METHODS, name='cl_detection_mode')
        self._check(road, "Usa l'intensità (sezioni LAS o CSV)", self.cl_use_intensity_var, name='cl_use_intensity')
        self._check(road, "Fermati alla linea di margine", self.cl_stop_at_edge_line_var, name='cl_stop_at_edge_line')
        for name in ('cl_xmin', 'cl_xmax', 'cl_seed_halfwidth', 'cl_cell_width', 'cl_percentile', 'cl_curb_step',
                     'cl_roughness_max', 'cl_max_empty_gap', 'cl_max_occlusion', 'cl_marking_max', 'cl_intensity_k',
                     'cl_barrier_max_height'):
            self._cl_entry(road, name)
        legacy = ttk.LabelFrame(road, text="Solo metodo «Automatico da traiettoria» (v22)", padding=6)
        legacy.pack(fill=tk.X, pady=(6, 0))
        for name in ('cl_tolerance', 'cl_max_step', 'cl_max_slope', 'cl_model_tolerance', 'cl_gap_cells'):
            self._cl_entry(legacy, name)

        vehicle = ttk.LabelFrame(controls, text="3. Mezzo speciale (verifica di transito)", padding=8)
        vehicle.pack(fill=tk.X, pady=(0, 8))
        self._check(vehicle, "Calcola nel corridoio del mezzo", self.cl_enable_vehicle_corridor_var,
                    tooltip="Se disattivato, l'altezza è il minimo sull'intero piano viabile.")
        self._combo(vehicle, "Posizione:", self.cl_vehicle_mode_var, ["Centrata sulla traiettoria", "Posizione ottimale"],
                    tooltip="Posizione ottimale: il corridoio viene traslato sulla carreggiata per massimizzare "
                            "l'altezza libera (il mezzo può usare anche l'altra corsia).")
        for name in ('cl_vehicle_width', 'cl_lateral_margin', 'cl_center_step', 'cl_required_height', 'cl_vertical_margin'):
            self._cl_entry(vehicle, name)

        obstacle = ttk.LabelFrame(controls, text="4. Ostacoli", padding=8)
        obstacle.pack(fill=tk.X, pady=(0, 8))
        self._check(obstacle, "Escludi i veicoli (traffico) dalla verifica", self.cl_exclude_grounded_var,
                    name='cl_exclude_grounded')
        for name in ('cl_hmin', 'cl_hmax', 'cl_obstacle_bin', 'cl_cluster_radius', 'cl_cluster_min_points',
                     'cl_vehicle_max_height', 'cl_vehicle_max_width', 'cl_min_points', 'cl_persistence',
                     'cl_persistence_tolerance'):
            self._cl_entry(obstacle, name)

        gaps = ttk.LabelFrame(controls, text="5. Superamento interferenze", padding=8)
        gaps.pack(fill=tk.X, pady=(0, 8))
        self._check(gaps, "Ricostruisci buchi compatibili nel bitume", self.cl_bridge_gaps_var,
                    tooltip="Ricostruisce lacune interne del bitume (veicoli, ombre) se compatibili.")
        self._cl_entry(gaps, 'cl_bridge_max_gap')
        self._cl_entry(gaps, 'cl_bridge_max_dz')

        view = ttk.LabelFrame(controls, text="6. Visualizzazione", padding=8)
        view.pack(fill=tk.X, pady=(0, 8))
        for name in ('cl_plot_xmin', 'cl_plot_xmax', 'cl_plot_y_offset'):
            self._cl_entry(view, name)
        self._combo(view, "Scala sezione:", self.cl_section_display_mode_var, ["Leggibile", "Metrica 1:1"],
                    command=lambda e: self._refresh_clearance_plot())
        for text, var in [("Punti sezione", self.cl_show_raw_points_var), ("Colora i punti per intensità", self.cl_color_intensity_var),
                          ("Piano viabile", self.cl_show_road_var), ("Bordi e motivi di arresto", self.cl_show_road_bounds_var),
                          ("Corridoio e sagoma del mezzo", self.cl_show_vehicle_var),
                          ("Altezza/ostacolo critico", self.cl_show_critical_var)]:
            self._check(view, text, var, command=self._refresh_clearance_plot)

        run = ttk.LabelFrame(controls, text="7. Calcolo ed esportazione", padding=8)
        run.pack(fill=tk.X, pady=(0, 8))
        self.calculate_clearance_button = self._button(run, "Calcola altezze libere", self._calculate_clearances,
                                                       style="Accent.TButton", fill=tk.X, pady=(0, 4))
        self._check(run, "Usa tutti i core della CPU (processi paralleli)", self.cl_use_processes_var,
                    tooltip="Con molte sezioni il calcolo usa più processi in parallelo. "
                            "Disattivare solo in caso di problemi.")
        self._button(run, "Esporta riepilogo CSV", self._export_clearance_csv, fill=tk.X, pady=2)
        self._button(run, "Esporta KML (tracciato e punti critici)", self._export_clearance_kml, fill=tk.X, pady=2)
        ttk.Label(run, textvariable=self.cl_progress_text_var, style="Hint.TLabel", wraplength=400).pack(
            anchor="w", pady=(6, 0))

        # --- Risultati ---
        table_box = ttk.LabelFrame(display, text="Risultati", padding=6)
        table_box.pack(fill=tk.X)
        filter_bar = ttk.Frame(table_box)
        filter_bar.pack(fill=tk.X, pady=(0, 4))
        ttk.Label(filter_bar, text="Stato:").pack(side=tk.LEFT)
        self.cl_filter_status_combo = ttk.Combobox(filter_bar, textvariable=self.cl_filter_status_var,
                                                   values=["Tutti"], state="readonly", width=18)
        self.cl_filter_status_combo.pack(side=tk.LEFT, padx=(3, 8))
        ttk.Label(filter_bar, text="Esito:").pack(side=tk.LEFT)
        ttk.Combobox(filter_bar, textvariable=self.cl_filter_verdict_var, state="readonly", width=11,
                     values=["Tutti", VERDICT_FAIL, VERDICT_LIMIT, VERDICT_PASS]).pack(side=tk.LEFT, padx=(3, 8))
        ttk.Label(filter_bar, text="Classe:").pack(side=tk.LEFT)
        self.cl_filter_class_combo = ttk.Combobox(filter_bar, textvariable=self.cl_filter_class_var,
                                                  values=["Tutte"], state="readonly", width=20)
        self.cl_filter_class_combo.pack(side=tk.LEFT, padx=(3, 8))
        ttk.Label(filter_bar, text="Altezza:").pack(side=tk.LEFT)
        ttk.Combobox(filter_bar, textvariable=self.cl_filter_height_var, state="readonly", width=15,
                     values=HEIGHT_FILTERS).pack(side=tk.LEFT, padx=(3, 8))
        ttk.Label(filter_bar, text="H min:").pack(side=tk.LEFT)
        ttk.Entry(filter_bar, textvariable=self.cl_filter_hmin_var, width=6).pack(side=tk.LEFT, padx=(3, 5))
        ttk.Label(filter_bar, text="H max:").pack(side=tk.LEFT)
        ttk.Entry(filter_bar, textvariable=self.cl_filter_hmax_var, width=6).pack(side=tk.LEFT, padx=(3, 8))
        ttk.Label(filter_bar, text="File:").pack(side=tk.LEFT)
        file_entry = ttk.Entry(filter_bar, textvariable=self.cl_filter_file_var, width=14)
        file_entry.pack(side=tk.LEFT, padx=(3, 8))
        file_entry.bind('<Return>', lambda e: self._apply_clearance_filters())
        ttk.Button(filter_bar, text="Applica", command=self._apply_clearance_filters).pack(side=tk.LEFT, padx=2)
        ttk.Button(filter_bar, text="Azzera", command=self._reset_clearance_filters).pack(side=tk.LEFT, padx=2)
        ttk.Label(table_box, textvariable=self.cl_summary_var, style="Summary.TLabel").pack(anchor="w", pady=(0, 4))

        tree_frame = ttk.Frame(table_box)
        tree_frame.pack(fill=tk.X)
        cols = ("file", "left", "right", "width", "height", "verdict", "margin", "offset", "critical", "class", "status")
        self.clearance_tree = ttk.Treeview(tree_frame, columns=cols, show="headings", height=8)
        self._tree_titles = {"file": "Sezione", "left": "Bordo SX", "right": "Bordo DX", "width": "Largh. [m]",
                             "height": "H libera [m]", "verdict": "Esito", "margin": "Margine [m]",
                             "offset": "Offset mezzo", "critical": "X critico",
                             "class": "Classe ostacolo", "status": "Stato"}
        widths = {"file": 160, "left": 70, "right": 70, "width": 70, "height": 85, "verdict": 90, "margin": 80,
                  "offset": 80, "critical": 70, "class": 190, "status": 150}
        for col in cols:
            self.clearance_tree.heading(col, text=self._tree_titles[col],
                                        command=lambda c=col: self._sort_clearance_tree(c))
            self.clearance_tree.column(col, width=widths[col], anchor="center")
        for tag, color in HEIGHT_TAG_COLORS.items():
            self.clearance_tree.tag_configure(tag, background=color)
        self.clearance_tree.tag_configure("error", foreground="#6b6b6b")
        for tag, color in (("v_fail", "#f8d7da"), ("v_limit", "#ffe0b2"), ("v_pass", "#dcf2dc")):
            self.clearance_tree.tag_configure(tag, background=color)
        tree_scroll = ttk.Scrollbar(tree_frame, orient="vertical", command=self.clearance_tree.yview)
        self.clearance_tree.configure(yscrollcommand=tree_scroll.set)
        tree_scroll.pack(side=tk.RIGHT, fill=tk.Y)
        self.clearance_tree.pack(side=tk.LEFT, fill=tk.X, expand=True)
        self.clearance_tree.bind("<<TreeviewSelect>>", self._show_clearance_result)

        graph_actions = ttk.LabelFrame(display, text="Grafico sezione", padding=6)
        graph_actions.pack(fill=tk.X, pady=(8, 0))
        ttk.Label(graph_actions, text="Formato:").pack(side=tk.LEFT)
        ttk.Combobox(graph_actions, textvariable=self.cl_graph_export_format_var,
                     values=['.png', '.jpg', '.tif', '.pdf', '.svg'], state='readonly', width=6).pack(
            side=tk.LEFT, padx=(4, 10))
        ttk.Label(graph_actions, text="DPI:").pack(side=tk.LEFT)
        ttk.Combobox(graph_actions, textvariable=self.cl_graph_export_dpi_var,
                     values=['150', '200', '300', '600'], state='readonly', width=6).pack(side=tk.LEFT, padx=(4, 10))
        self._button(graph_actions, "Esporta grafico selezionato", self._export_selected_clearance_graph,
                     side=tk.LEFT, padx=4)
        self._button(graph_actions, "Esporta tutti i grafici", self._export_all_clearance_graphs, side=tk.LEFT, padx=4)

        section_box = ttk.LabelFrame(display, text="Sezione trasversale e altezza libera", padding=5)
        section_box.pack(fill=tk.BOTH, expand=True, pady=(8, 0))
        self.fig_clearance = Figure(figsize=(11, 7), dpi=100)
        self.ax_clearance = self.fig_clearance.add_subplot(111)
        self.canvas_clearance = self._FigureCanvasTkAgg(self.fig_clearance, master=section_box)
        toolbar_frame = ttk.Frame(section_box)
        toolbar_frame.pack(side=tk.TOP, fill=tk.X)
        self.section_toolbar = self._NavigationToolbar2Tk(self.canvas_clearance, toolbar_frame, pack_toolbar=False)
        self.section_toolbar.update()
        self.section_toolbar.pack(side=tk.LEFT, fill=tk.X)
        ttk.Button(toolbar_frame, text="Ripristina vista", command=self._refresh_clearance_plot).pack(side=tk.RIGHT,
                                                                                                    padx=4)
        self.canvas_clearance.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.ax_clearance.set_xlabel("Ascissa trasversale [m]")
        self.ax_clearance.set_ylabel("Quota [m]")
        self.ax_clearance.grid(True, alpha=0.3)
        self.canvas_clearance.draw_idle()

    # ------------------------------------------------------------------ parametri
    def _current_clearance_params(self, show_errors=True):
        names = [n for n in self.CLEARANCE_FIELDS if not n.startswith('cl_plot')]
        if show_errors:
            values = self._validate(names, "Parametri altezze libere")
            if values is None:
                return None
        else:
            values = {}
            for name in names:
                ok, value, _error = self._check_field(name)
                if not ok:
                    return None
                values[name] = value
        p = {"xmin": values['cl_xmin'], "xmax": values['cl_xmax'], "seed_halfwidth": values['cl_seed_halfwidth'],
             "cell": values['cl_cell_width'], "percentile": values['cl_percentile'], "ransac": values['cl_tolerance'],
             "max_step": values['cl_max_step'], "max_slope": values['cl_max_slope'],
             "model_tolerance": values['cl_model_tolerance'], "gap_cells": int(values['cl_gap_cells']),
             "vehicle_enabled": self.cl_enable_vehicle_corridor_var.get(),
             "vehicle_width": values['cl_vehicle_width'], "margin": values['cl_lateral_margin'],
             "vehicle_mode": self.cl_vehicle_mode_var.get(), "center_step": values['cl_center_step'],
             "hmin": values['cl_hmin'], "hmax": values['cl_hmax'], "obstacle_bin": values['cl_obstacle_bin'],
             "min_points": int(values['cl_min_points']), "persistence": int(values['cl_persistence']),
             "persistence_tolerance": values['cl_persistence_tolerance'],
             "bridge_gaps": self.cl_bridge_gaps_var.get(), "bridge_max_gap": values['cl_bridge_max_gap'],
             "bridge_max_dz": values['cl_bridge_max_dz'], "detection_mode": self.cl_detection_mode_var.get(),
             "use_intensity": self.cl_use_intensity_var.get(), "stop_at_edge_line": self.cl_stop_at_edge_line_var.get(),
             "curb_step": values['cl_curb_step'], "roughness_max": values['cl_roughness_max'],
             "max_empty_gap": values['cl_max_empty_gap'], "max_occlusion": values['cl_max_occlusion'],
             "marking_max": values['cl_marking_max'], "intensity_k": values['cl_intensity_k'],
             "barrier_max_height": values['cl_barrier_max_height'], "cluster_radius": values['cl_cluster_radius'],
             "cluster_min_points": int(values['cl_cluster_min_points']),
             "exclude_grounded": self.cl_exclude_grounded_var.get(),
             "vehicle_max_height": values['cl_vehicle_max_height'], "vehicle_max_width": values['cl_vehicle_max_width'],
             "required_height": values['cl_required_height'], "vertical_margin": values['cl_vertical_margin']}
        problems = []
        if p["xmin"] >= p["xmax"]:
            problems.append("Il limite di ricerca SX deve essere minore del limite DX.")
        if p["hmin"] >= p["hmax"]:
            problems.append("H ricerca min deve essere minore di H ricerca max.")
        if problems:
            if show_errors:
                messagebox.showerror("Parametri altezze libere", "\n".join(problems))
            return None
        return p

    def _clearance_plot_options(self):
        def number(var, default):
            try:
                return parse_float(var.get())
            except ValueError:
                return default
        xmin, xmax = number(self.cl_plot_xmin_var, -8.0), number(self.cl_plot_xmax_var, 12.0)
        if xmin >= xmax:
            xmin, xmax = -8.0, 12.0
        offset = abs(number(self.cl_plot_y_offset_var, 10.0)) or 10.0
        return {"show_raw": self.cl_show_raw_points_var.get(), "show_road": self.cl_show_road_var.get(),
                "show_bounds": self.cl_show_road_bounds_var.get(), "show_vehicle": self.cl_show_vehicle_var.get(),
                "show_critical": self.cl_show_critical_var.get(), "xmin": xmin, "xmax": xmax, "y_offset": offset,
                "metric": self.cl_section_display_mode_var.get() == 'Metrica 1:1',
                "color_intensity": self.cl_color_intensity_var.get()}

    # ------------------------------------------------------------------ cartelle e report
    def _choose_cl_input(self):
        folder = filedialog.askdirectory(title="Seleziona la cartella delle sezioni DXF",
                                         initialdir=self.cl_input_var.get().strip() or
                                         self._last_dirs.get('clearance') or None)
        if folder:
            self._last_dirs['clearance'] = folder
            self._set_clearance_input(folder)

    def _set_clearance_input(self, folder):
        self.cl_input_var.set(folder)
        with self._cache_lock:
            self._clearance_dxf_cache.clear()
        if not self.cl_output_var.get().strip():
            self.cl_output_var.set(os.path.join(folder, "ALTEZZE_LIBERE"))
        self._load_clearance_report_from_folder(folder)

    def _choose_cl_output(self):
        folder = filedialog.askdirectory(title="Seleziona la cartella dei risultati",
                                         initialdir=self.cl_output_var.get().strip() or None)
        if folder:
            self.cl_output_var.set(folder)

    def _use_extraction_output_for_clearance(self, show_tab=True):
        folder = self.out_dir_var.get().strip()
        if not folder or not os.path.isdir(folder):
            messagebox.showwarning("Sezioni DXF", "Imposta prima la cartella di destinazione nella scheda Estrazione.")
            return False
        self.cl_output_var.set(os.path.join(folder, "ALTEZZE_LIBERE"))
        self._set_clearance_input(folder)
        if show_tab:
            self.notebook.select(1)
        self._log(f"Altezze libere: input impostato sulle sezioni estratte ({folder}).")
        return True

    def _find_clearance_report(self, folder):
        """Trova il riepilogo (anche con prefisso strada/km) nella cartella dei DXF, in
        ALTEZZE_LIBERE oppure in una sua sottocartella di output."""
        def in_folder(sub):
            found = glob.glob(os.path.join(glob.escape(sub), "*riepilogo_altezze_transitabili.csv"))
            return sorted(found, key=os.path.getmtime, reverse=True)
        for sub in (folder, os.path.join(folder, "ALTEZZE_LIBERE")):
            found = in_folder(sub)
            if found:
                return found[0]
        try:
            subfolders = [os.path.join(folder, d) for d in os.listdir(folder)
                          if os.path.isdir(os.path.join(folder, d))]
        except OSError:
            return None
        found = [path for sub in subfolders for path in in_folder(sub)]
        return max(found, key=os.path.getmtime) if found else None

    def _find_clearance_dxf(self, filename, root=None):
        root = (root if root is not None else self.cl_input_var.get()).strip()
        if not root or not os.path.isdir(root):
            return None
        direct = os.path.join(root, filename)
        if os.path.isfile(direct):
            return direct
        target = filename.lower()
        for current, _, files in os.walk(root):
            for name in files:
                if name.lower() == target:
                    return os.path.join(current, name)
        return None

    def _load_clearance_report_from_folder(self, folder):
        """Carica il riepilogo esistente senza ricalcolare le sezioni DXF (formati v20-v22.1)."""
        report = self._find_clearance_report(folder)
        if report is None:
            try:
                count = len([f for f in os.listdir(folder) if f.lower().endswith('.dxf')])
            except OSError:
                count = 0
            self.cl_progress_text_var.set(f"Cartella caricata: {count} DXF; nessun riepilogo disponibile.")
            return
        pd = _pd()
        try:
            df = pd.read_csv(report, sep=';', decimal=',')
            if not {'file', 'stato'}.issubset(df.columns):
                raise ValueError("colonne obbligatorie mancanti: file, stato")

            def flag(value):
                if isinstance(value, (bool, np.bool_)):
                    return bool(value)
                if value is None or (isinstance(value, float) and np.isnan(value)):
                    return False
                return str(value).strip().lower() in ("true", "1", "si", "sì", "yes", "vero")

            def text(value, default=''):
                if value is None or (isinstance(value, float) and np.isnan(value)):
                    return default
                value = str(value)
                return default if value.lower() == 'nan' else value

            def number(value):
                try:
                    return float(value) if pd.notna(value) else np.nan
                except Exception:
                    return np.nan

            specs = [(column, key, kind) for column, _label, key, kind in CLEARANCE_COLUMNS
                     if column in df.columns and not key.startswith(('route:', 'vehicle:'))
                     and key not in ('row', 'road_z_critical')]
            results = []
            for _, row in df.iterrows():
                result = {'report_only': True}
                for column, key, kind in specs:
                    raw = row.get(column)
                    if key == 'profile_number':
                        value = number(raw)
                        if np.isfinite(value):
                            result['profile_index'] = int(value) - 1
                    elif kind == 'bool':
                        result[key] = flag(raw)
                    elif kind == 'text':
                        result[key] = text(raw)
                    else:
                        result[key] = number(raw)
                h = number(row.get('altezza_transitabile_m'))
                is_free = text(row.get('stato')).strip().upper().startswith('LIBERO')
                result['vehicle'] = None if not np.isfinite(h) and not is_free else (
                    np.inf if is_free and not np.isfinite(h) else h, number(row.get('offset_centro_mezzo_m')),
                    number(row.get('x_ostacolo_critico_m')), number(row.get('quota_ostacolo_critico_m')))
                result['file'] = text(row.get('file'))
                result['status'] = text(row.get('stato'))
                if not result.get('obstacle_class'):
                    result['obstacle_class'] = 'NON CLASSIFICATO'
                result.setdefault('profile_index', len(results))
                results.append(result)
            self.clearance_results = results
            if len(df):
                for column, variable in (("nome_strada", self.road_name_var), ("km_iniziale", self.km_start_var),
                                         ("km_finale", self.km_end_var)):
                    if column in df.columns and pd.notna(df.iloc[0].get(column)):
                        variable.set(str(df.iloc[0][column]))
            self.clearance_report_crs = None
            for crs_column in ("crs_asse", "epsg", "crs"):
                if crs_column in df.columns and len(df) and pd.notna(df.iloc[0].get(crs_column)):
                    try:
                        self.clearance_report_crs = CRS.from_user_input(str(df.iloc[0][crs_column])) if CRS else None
                    except Exception:
                        self.clearance_report_crs = None
                    break
            self.clearance_report_mode = True
            self._refresh_clearance_status_values()
            self._apply_clearance_filters()
            self.cl_progress_text_var.set(f"Riepilogo caricato: {len(results)} risultati – {os.path.basename(report)}")
            self._log(f"Riepilogo altezze libere caricato: {len(results)} risultati ({report}).", 'success')
        except Exception as exc:
            self.cl_progress_text_var.set("Errore caricamento riepilogo")
            messagebox.showerror("Riepilogo altezze libere", f"Impossibile caricare il riepilogo:\n{exc}")

    # ------------------------------------------------------------------ tabella risultati
    def _refresh_clearance_status_values(self):
        statuses = sorted({str(r.get('status', '')).strip() for r in self.clearance_results
                           if str(r.get('status', '')).strip()})
        self.cl_filter_status_combo['values'] = ['Tutti'] + statuses
        classes = sorted({str(r.get('obstacle_class', '')).strip() for r in self.clearance_results
                          if str(r.get('obstacle_class', '')).strip()})
        self.cl_filter_class_combo['values'] = ['Tutte'] + classes
        if self.cl_filter_status_var.get() not in self.cl_filter_status_combo['values']:
            self.cl_filter_status_var.set('Tutti')
        if self.cl_filter_class_var.get() not in self.cl_filter_class_combo['values']:
            self.cl_filter_class_var.set('Tutte')

    @staticmethod
    def _clearance_result_height(result):
        vehicle = result.get('vehicle')
        return float(vehicle[0]) if vehicle and np.isfinite(vehicle[0]) else (np.inf if vehicle else np.nan)

    def _apply_clearance_filters(self):
        try:
            hmin = parse_float(self.cl_filter_hmin_var.get()) if self.cl_filter_hmin_var.get().strip() else None
            hmax = parse_float(self.cl_filter_hmax_var.get()) if self.cl_filter_hmax_var.get().strip() else None
        except ValueError:
            messagebox.showerror("Filtri", "H min e H max devono essere numeri validi")
            return
        status_filter = self.cl_filter_status_var.get()
        verdict_filter = self.cl_filter_verdict_var.get()
        class_filter = self.cl_filter_class_var.get()
        height_filter = self.cl_filter_height_var.get()
        file_filter = self.cl_filter_file_var.get().strip().lower()
        ranges = {'< 4.00 m': (-np.inf, 4.0), '4.00 - 4.50 m': (4.0, 4.5), '4.50 - 5.00 m': (4.5, 5.0),
                  '5.00 - 5.50 m': (5.0, 5.5), '>= 5.50 m': (5.5, np.inf)}
        selected = []
        for i, result in enumerate(self.clearance_results):
            h = self._clearance_result_height(result)
            if status_filter != 'Tutti' and str(result.get('status', '')) != status_filter:
                continue
            if verdict_filter != 'Tutti' and not str(result.get('verdict', '') or '').startswith(verdict_filter):
                continue
            if class_filter != 'Tutte' and str(result.get('obstacle_class', '')) != class_filter:
                continue
            if file_filter and file_filter not in str(result.get('file', '')).lower():
                continue
            if hmin is not None and (not np.isfinite(h) or h < hmin):
                continue
            if hmax is not None and (not np.isfinite(h) or h > hmax):
                continue
            if height_filter in ranges:
                low, high = ranges[height_filter]
                if not (np.isfinite(h) and low <= h < high):
                    continue
            if height_filter == 'LIBERA' and not np.isinf(h):
                continue
            selected.append(i)
        self.clearance_filtered_indices = selected
        self._populate_clearance_tree(selected)
        self._update_clearance_summary(selected)

    def _reset_clearance_filters(self):
        self.cl_filter_verdict_var.set('Tutti')
        self.cl_filter_status_var.set('Tutti')
        self.cl_filter_class_var.set('Tutte')
        self.cl_filter_height_var.set('Tutte')
        self.cl_filter_hmin_var.set('')
        self.cl_filter_hmax_var.set('')
        self.cl_filter_file_var.set('')
        self._apply_clearance_filters()

    def _update_clearance_summary(self, indices):
        if not self.clearance_results:
            self.cl_summary_var.set("")
            return
        counts = {tag: 0 for tag in HEIGHT_TAG_COLORS}
        lowest, lowest_file = np.inf, ""
        for i in indices:
            r = self.clearance_results[i]
            h = self._clearance_result_height(r)
            tag = height_class_tag(h, r.get('status', ''))
            if tag:
                counts[tag] += 1
            if np.isfinite(h) and h < lowest:
                lowest, lowest_file = h, r.get('file', '')
        parts = [f"{len(indices)} di {len(self.clearance_results)} sezioni"]
        verdicts = [str(self.clearance_results[i].get('verdict', '') or '') for i in indices]
        if any(verdicts):
            fail = sum(v.startswith(VERDICT_FAIL) for v in verdicts)
            limit = sum(v.startswith(VERDICT_LIMIT) for v in verdicts)
            parts.append(f"NON PASSA: {fail} · AL LIMITE: {limit} · PASSA: {sum(v.startswith(VERDICT_PASS) for v in verdicts)}")
            margins = [(self.clearance_results[i].get('height_margin', np.nan), self.clearance_results[i].get('file', ''))
                       for i in indices]
            margins = [(m, f) for m, f in margins if m is not None and np.isfinite(m)]
            if margins:
                worst = min(margins)
                parts.append(f"margine minimo {worst[0]:+.2f} m ({worst[1]})")
        if np.isfinite(lowest):
            parts.append(f"H min {lowest:.2f} m ({lowest_file})")
        labels = (("h_crit", "<4,00"), ("h_warn", "4,00-4,50"), ("h_check", "4,50-5,00"), ("h_ok", "5,00-5,50"),
                  ("h_wide", "≥5,50"), ("free", "libere"), ("error", "errori"))
        parts.extend(f"{label}: {counts[tag]}" for tag, label in labels if counts[tag])
        self.cl_summary_var.set("   ·   ".join(parts))

    def _sort_key(self, index, column):
        r = self.clearance_results[index]
        vehicle = r.get('vehicle')
        numeric = {"left": r.get('road_left', np.nan), "right": r.get('road_right', np.nan),
                   "width": r.get('road_width', np.nan), "height": self._clearance_result_height(r),
                   "offset": vehicle[1] if vehicle else np.nan, "critical": vehicle[2] if vehicle else np.nan}
        numeric["margin"] = r.get('height_margin', np.nan)
        if column == "verdict":
            text = str(r.get('verdict', '') or '')
            rank = 0 if text.startswith(VERDICT_FAIL) else 1 if text.startswith(VERDICT_LIMIT) else 2 if text.startswith(VERDICT_PASS) else 3
            return (0, rank) if rank < 3 else (1, 0.0)
        if column in numeric:
            value = numeric[column]
            try:
                value = float(value)
            except (TypeError, ValueError):
                value = np.nan
            return (1, 0.0) if np.isnan(value) else (0, value)
        key = {"file": "file", "class": "obstacle_class", "status": "status"}[column]
        return (0, str(r.get(key, '')).lower())

    def _sort_clearance_tree(self, column):
        previous, descending = self._tree_sort
        descending = (not descending) if previous == column else False
        self._tree_sort = (column, descending)
        for col, title in self._tree_titles.items():
            arrow = (" ▼" if descending else " ▲") if col == column else ""
            self.clearance_tree.heading(col, text=title + arrow)
        self._populate_clearance_tree(self.clearance_filtered_indices, keep_selection=True)

    def _populate_clearance_tree(self, indices=None, keep_selection=False):
        previous = self.clearance_tree.selection()
        children = self.clearance_tree.get_children()
        if children:
            self.clearance_tree.delete(*children)
        indices = list(range(len(self.clearance_results))) if indices is None else list(indices)
        column, descending = self._tree_sort
        if column:
            numeric = [i for i in indices if self._sort_key(i, column)[0] == 0]
            missing = [i for i in indices if self._sort_key(i, column)[0] == 1]
            numeric.sort(key=lambda i: self._sort_key(i, column), reverse=descending)
            indices = numeric + missing  # valori mancanti sempre in fondo

        def fmt(value):
            try:
                return f'{float(value):.2f}' if np.isfinite(value) else ''
            except (TypeError, ValueError):
                return ''
        for i in indices:
            result = self.clearance_results[i]
            vehicle = result.get('vehicle')
            h = self._clearance_result_height(result)
            h_text = 'LIBERA' if np.isinf(h) else (f'{h:.3f}' if np.isfinite(h) else '')
            verdict = str(result.get('verdict', '') or '')
            margin = result.get('height_margin', np.nan)
            values = (result.get('file', ''), fmt(result.get('road_left', np.nan)),
                      fmt(result.get('road_right', np.nan)), fmt(result.get('road_width', np.nan)), h_text,
                      verdict, (f'{margin:+.2f}' if margin is not None and np.isfinite(margin) else ''),
                      fmt(vehicle[1]) if vehicle else '', fmt(vehicle[2]) if vehicle else '',
                      result.get('obstacle_class', ''), result.get('status', ''))
            tag = height_class_tag(h, result.get('status', ''))
            if verdict and tag != "error":
                tag = "v_fail" if verdict.startswith(VERDICT_FAIL) else ("v_limit" if verdict.startswith(VERDICT_LIMIT) else "v_pass")
            self.clearance_tree.insert('', tk.END, iid=str(i), values=values, tags=(tag,) if tag else ())
        if keep_selection and previous and self.clearance_tree.exists(previous[0]):
            self.clearance_tree.selection_set(previous[0])  # selezione conservata, lista dall'inizio
            self.clearance_tree.yview_moveto(0.0)
        elif indices:
            iid = str(indices[0])
            self.clearance_tree.selection_set(iid)
            self.clearance_tree.focus(iid)
            self.clearance_tree.see(iid)

    # ------------------------------------------------------------------ calcolo
    def _calculate_clearances(self):
        if self._busy:
            return
        folder = self.cl_input_var.get().strip()
        if not os.path.isdir(folder):
            messagebox.showwarning("Input mancante", "Seleziona una cartella DXF valida.")
            return
        p = self._current_clearance_params()
        if p is None:
            return
        files, formats = self._section_files(folder)
        if not files:
            messagebox.showwarning("Sezioni", "Nessuna sezione (DXF, LAS o CSV) trovata nella cartella di input.")
            return
        self._log("Sezioni da analizzare: " + ", ".join(f"{count} {ext.upper().lstrip('.')}" for ext, count in formats.items())
                  + ("" if formats.get('.las') or formats.get('.laz') or formats.get('.csv') else
                     " (senza intensità: per un piano viabile più preciso esportare anche le sezioni LAS)"))
        self.cl_progress_text_var.set(f"Calcolo di {len(files)} sezioni in corso…")
        self._run_task("Calcolo altezze libere", self._task_clearances, files, p, self.cl_use_processes_var.get(),
                       on_success=self._on_clearances_done)

    @staticmethod
    def _section_files(folder):
        """Una sezione per nome: LAS/LAZ (con intensità) preferiti a CSV e DXF."""
        best = {}
        for name in os.listdir(folder):
            low = name.lower()
            stem, ext = os.path.splitext(low)
            if ext not in SECTION_EXTENSIONS or any(tag in low for tag in ("planimetria_sezioni", "riepilogo", "report_coordinate")):
                continue
            path = os.path.join(folder, name)
            if ext == '.csv' and not is_section_csv(path):
                continue
            rank = SECTION_EXTENSIONS.index(ext)
            if stem not in best or rank < best[stem][0]:
                best[stem] = (rank, path)
        files = [best[k][1] for k in sorted(best)]
        formats = {}
        for path in files:
            ext = os.path.splitext(path)[1].lower()
            formats[ext] = formats.get(ext, 0) + 1
        return files, formats

    def _task_clearances(self, files, p, use_processes):
        started = time.perf_counter()

        def progress(done, total):
            self._progress(done * 100.0 / total, f"Calcolo altezze libere: {done}/{total} sezioni")

        results, mode = run_clearance_batch(files, p, progress=progress, cancel=self._cancel,
                                            use_processes=use_processes)
        apply_longitudinal_persistence(results, p)
        refine_false_positive_classification(results, p)
        return {'results': results, 'mode': mode, 'elapsed': time.perf_counter() - started}

    def _on_clearances_done(self, payload):
        results = payload['results']
        self.clearance_results = results
        self.clearance_report_mode = False
        with self._cache_lock:
            self._clearance_dxf_cache.clear()
        missing = self._attach_clearance_report_coordinates()
        self._autofill_route_from_results()
        self._refresh_clearance_status_values()
        self._reset_clearance_filters()
        saved = None
        try:
            saved = self._export_clearance_csv(silent=True)
        except Exception as exc:
            messagebox.showerror("Salvataggio riepilogo", f"Calcolo completato ma CSV non salvato:\n{exc}")
        errors = sum(1 for r in results if str(r.get('status', '')).upper().startswith('ERRORE'))
        located = len(results) - missing
        verdicts = [str(r.get('verdict', '') or '') for r in results]
        if any(verdicts):
            fail = [r for r in results if str(r.get('verdict', '') or '').startswith(VERDICT_FAIL)]
            limit = [r for r in results if str(r.get('verdict', '') or '').startswith(VERDICT_LIMIT)]
            if fail:
                worst = min(fail, key=lambda r: r.get('height_margin', 0.0) if np.isfinite(r.get('height_margin', np.nan)) else 0.0)
                outcome = (f"ESITO ITINERARIO: NON PASSA in {len(fail)} sezioni (la più critica: {worst.get('file', '')})")
            elif limit:
                outcome = f"ESITO ITINERARIO: AL LIMITE in {len(limit)} sezioni"
            else:
                outcome = "ESITO ITINERARIO: PASSA in tutte le sezioni"
            self._log(outcome, 'error' if fail else ('warning' if limit else 'success'))
        text = (f"Analizzate {len(results)} sezioni in {payload['elapsed']:.1f} s ({payload['mode']})"
                + (f"; {errors} con errori" if errors else "") + f"; coordinate disponibili per {located}.")
        self.cl_progress_text_var.set(text)
        self._log(text, 'warning' if errors else 'success')
        if saved:
            self._log(f"Riepilogo salvato: {saved}")
        if missing:
            text += "\n\n" + self._missing_coordinates_hint(missing)
        if any(verdicts):
            text = outcome + "\n\n" + text
        messagebox.showinfo("Altezze libere", text + (f"\n\nRiepilogo: {saved}" if saved else ""))

    # ------------------------------------------------------------------ visualizzazione
    def _refresh_clearance_plot(self):
        if hasattr(self, "clearance_tree") and self.clearance_tree.selection():
            self._show_clearance_result()

    def _load_existing_profile_for_result(self, result_index, params=None, folder=None):
        """Ricarica i dati grafici di un risultato letto dal riepilogo (relettura del DXF).
        Non tocca Tk: utilizzabile anche dai thread. Restituisce (ok, messaggio)."""
        result = self.clearance_results[result_index]
        filename = result.get("file", "")
        with self._cache_lock:
            cached = self._clearance_dxf_cache.get(filename)
            if cached is not None:
                self._clearance_dxf_cache.move_to_end(filename)
        if cached is not None:
            result.update(cached)
            return True, ""
        path = self._find_clearance_dxf(filename, folder)
        if path is None:
            return False, f"DXF {filename} non trovato"
        if params is None:
            return False, "parametri non validi"
        try:
            full = analyze_clearance_dxf(path, params)
        except Exception as exc:
            return False, f"Profilo {filename} non visualizzabile: {exc}"
        payload = {k: full[k] for k in ("points", "road_x", "road_z", "road_bridged", "obstacle_x", "clearance",
                                        "obstacle_z") if k in full}
        for key in ("road_left", "road_right", "road_width", "corridor_width"):
            try:
                missing = not np.isfinite(result.get(key, np.nan))
            except TypeError:
                missing = True
            if missing:
                payload[key] = full.get(key, np.nan)
        with self._cache_lock:
            self._clearance_dxf_cache[filename] = payload
            while len(self._clearance_dxf_cache) > 20:
                self._clearance_dxf_cache.popitem(last=False)
        result.update(payload)
        return True, ""

    def _show_clearance_result(self, event=None):
        selected = self.clearance_tree.selection()
        if not selected:
            return
        result_index = int(selected[0])
        r = self.clearance_results[result_index]
        if "points" not in r:
            ok, message = self._load_existing_profile_for_result(
                result_index, self._current_clearance_params(show_errors=False), self.cl_input_var.get())
            if not ok:
                self.ax_clearance.clear()
                self.ax_clearance.text(0.5, 0.5, "Risultato caricato dal riepilogo.\nDXF associato non trovato o "
                                       f"non leggibile.\n\n{message}", ha='center', va='center',
                                       transform=self.ax_clearance.transAxes)
                self.ax_clearance.set_axis_off()
                self.canvas_clearance.draw_idle()
                return
        draw_clearance_result(self.ax_clearance, r, self._clearance_plot_options())
        self.fig_clearance.tight_layout()
        self.canvas_clearance.draw_idle()

    def _export_selected_clearance_graph(self):
        selected = self.clearance_tree.selection()
        if not selected:
            messagebox.showwarning("Grafico", "Selezionare prima una sezione nella tabella.")
            return
        idx = int(selected[0])
        r = self.clearance_results[idx]
        if "points" not in r:
            ok, message = self._load_existing_profile_for_result(
                idx, self._current_clearance_params(show_errors=False), self.cl_input_var.get())
            if not ok:
                messagebox.showwarning("Grafico", f"La sezione selezionata non ha dati grafici:\n{message}")
                return
        ext = self.cl_graph_export_format_var.get()
        path = filedialog.asksaveasfilename(
            initialdir=self.cl_output_var.get().strip() or self.cl_input_var.get().strip() or None,
            initialfile=os.path.splitext(r["file"])[0] + "_altezza" + ext, defaultextension=ext,
            filetypes=[("PNG", "*.png"), ("JPEG", "*.jpg"), ("TIFF", "*.tif"), ("PDF", "*.pdf"), ("SVG", "*.svg")])
        if not path:
            return
        render_clearance_graph(path, r, self._clearance_plot_options(), int(self.cl_graph_export_dpi_var.get()))
        self._log(f"Grafico salvato in {path}.", 'success')

    def _export_all_clearance_graphs(self):
        if self._busy:
            return
        if not self.clearance_results:
            messagebox.showwarning("Grafici", "Eseguire prima il calcolo delle altezze o caricare un riepilogo.")
            return
        base = self.cl_output_var.get().strip() or self.cl_input_var.get().strip()
        if not base:
            messagebox.showwarning("Grafici", "Impostare la cartella di output.")
            return
        out = os.path.join(base, "GRAFICI")
        self._run_task("Esportazione grafici", self._task_export_graphs, out, self.cl_graph_export_format_var.get(),
                       int(self.cl_graph_export_dpi_var.get()), self._clearance_plot_options(),
                       self._current_clearance_params(show_errors=False), self.cl_input_var.get(),
                       on_success=self._on_graphs_exported)

    def _task_export_graphs(self, out, ext, dpi, opts, params, folder):
        os.makedirs(out, exist_ok=True)
        exported, skipped = 0, 0
        total = len(self.clearance_results)
        for idx, r in enumerate(self.clearance_results):
            _check_cancel(self._cancel)
            if "points" not in r and not self._load_existing_profile_for_result(idx, params, folder)[0]:
                skipped += 1
                continue
            path = os.path.join(out, os.path.splitext(r["file"])[0] + "_altezza" + ext)
            render_clearance_graph(path, r, opts, dpi)
            exported += 1
            self._progress((idx + 1) * 100.0 / total, f"Esportazione grafici: {idx + 1}/{total}")
        return exported, skipped, out

    def _on_graphs_exported(self, payload):
        exported, skipped, out = payload
        text = f"Esportati {exported} grafici in {out}" + (f" ({skipped} non disponibili)" if skipped else "") + "."
        self._log(text, 'success')
        if messagebox.askyesno("Grafici esportati", text + "\n\nAprire la cartella?"):
            open_folder(out)

    # ------------------------------------------------------------------ coordinate, CSV e KML
    def _session_crs_text(self):
        crs = self.point_cloud_crs or self.trajectory_crs or self.clearance_report_crs
        return self._crs_label(crs) if crs is not None else ""

    def _clearance_source_crs(self):
        """CRS delle coordinate delle sezioni: dai metadati o dal riepilogo, altrimenti della sessione."""
        if CRS is not None:
            for result in self.clearance_results:
                if result.get('crs_text'):
                    try:
                        return CRS.from_user_input(result['crs_text'])
                    except Exception:
                        continue
        return self.trajectory_crs or self.point_cloud_crs or self.clearance_report_crs

    def _wgs84_transformer(self, crs_text, cache):
        if crs_text in cache:
            return cache[crs_text]
        transformer = None
        if CRS is not None and Transformer is not None:
            try:
                crs = CRS.from_user_input(crs_text) if crs_text else \
                    (self.trajectory_crs or self.point_cloud_crs or self.clearance_report_crs)
                if crs is not None:
                    transformer = Transformer.from_crs(crs, CRS.from_epsg(4326), always_xy=True)
            except Exception as exc:
                LOGGER.warning("CRS %s non utilizzabile per WGS84: %s", crs_text, exc)
        cache[crs_text] = transformer
        return transformer

    def _attach_clearance_report_coordinates(self):
        """Coordinate di ogni sezione e del suo punto critico, in ordine di affidabilità:
        1) metadati scritti nel DXF all'estrazione (v22.1 e successive);
        2) report coordinate dell'estrazione nella cartella dei DXF (anche quelli v20-v21);
        3) sezioni calcolate in questa sessione con lo stesso numero di profilo.
        Le coordinate di un riepilogo ricaricato non vengono sovrascritte.
        Restituisce il numero di sezioni rimaste senza coordinate."""
        folder = self.cl_input_var.get().strip()
        report_geoms = {}
        if folder and os.path.isdir(folder):
            try:
                report_geoms, _path = read_coordinate_report(folder)
            except Exception as exc:
                LOGGER.warning("Report coordinate non leggibile: %s", exc)
        session_crs = self._session_crs_text()
        use_order = len(self.profiles) == len(self.clearance_results)
        cache, missing = {}, 0
        for i, result in enumerate(self.clearance_results):
            vehicle = result.get('vehicle')
            result['critical_transverse_x'] = float(vehicle[2]) if vehicle and np.isfinite(vehicle[2]) else np.nan
            has_report_xy = bool(result.get('report_only') and np.isfinite(result.get('map_x', np.nan))
                                 and np.isfinite(result.get('map_y', np.nan)))
            if not has_report_xy:
                number = profile_number_from_filename(result.get('file', ''))
                meta = result.get('section_meta')
                if meta is None and result.get('report_only'):
                    path = self._find_clearance_dxf(result.get('file', ''), folder)
                    meta = read_section_metadata(path) if path else {}
                    result['section_meta'] = meta
                geom = section_geometry_from_metadata(meta)
                if geom is None and number is not None:
                    geom = report_geoms.get(number)
                if geom is None and self.profiles:
                    if number is not None and 1 <= number <= len(self.profiles):
                        index = number - 1
                    else:
                        index = i if use_order else None
                    if index is not None:
                        geom = section_geometry_from_profile(self.profiles[index], index + 1, session_crs)
                if geom is not None:
                    apply_section_geometry(result, geom)
                elif number is not None:
                    result['profile_index'] = number - 1
            if not (np.isfinite(result.get('map_x', np.nan)) and np.isfinite(result.get('map_y', np.nan))):
                missing += 1
                continue
            to_wgs84 = self._wgs84_transformer(result.get('crs_text') or session_crs, cache)
            if to_wgs84 is None:
                continue
            has_wgs = (np.isfinite(result.get('longitude_wgs84', np.nan)) and
                       np.isfinite(result.get('latitude_wgs84', np.nan)))
            if not (has_report_xy and has_wgs):
                lon, lat = to_wgs84.transform(result['map_x'], result['map_y'])
                result['longitude_wgs84'], result['latitude_wgs84'] = float(lon), float(lat)
            if np.isfinite(result.get('critical_map_x', np.nan)) and \
                    (not has_report_xy or not np.isfinite(result.get('critical_lon', np.nan))):
                lon, lat = to_wgs84.transform(result['critical_map_x'], result['critical_map_y'])
                result['critical_lon'], result['critical_lat'] = float(lon), float(lat)
        return missing

    def _effective_route_fields(self):
        """Dati della strada della GUI; i campi vuoti vengono presi dai metadati delle sezioni."""
        route = self._route_fields()
        for result in self.clearance_results:
            section_route = result.get('section_route') or {}
            for key in route:
                if not route[key] and section_route.get(key):
                    route[key] = str(section_route[key])
            if all(route.values()):
                break
        return route

    def _autofill_route_from_results(self):
        route = self._effective_route_fields()
        for key, variable in (("nome_strada", self.road_name_var), ("km_iniziale", self.km_start_var),
                              ("km_finale", self.km_end_var)):
            if not variable.get().strip() and route.get(key):
                variable.set(route[key])

    def _route_verdict_text(self):
        verdicts = [str(r.get('verdict', '') or '') for r in self.clearance_results]
        if not any(verdicts):
            return ""
        fail = sum(v.startswith(VERDICT_FAIL) for v in verdicts)
        limit = sum(v.startswith(VERDICT_LIMIT) for v in verdicts)
        required = next((r.get('required_height') for r in self.clearance_results
                         if r.get('required_height') is not None and np.isfinite(r.get('required_height'))), np.nan)
        head = f"mezzo alto {required:.2f} m: " if np.isfinite(required) else ""
        if fail:
            return head + f"NON PASSA in {fail} sezioni" + (f", AL LIMITE in {limit}" if limit else "")
        if limit:
            return head + f"AL LIMITE in {limit} sezioni"
        return head + "PASSA in tutte le sezioni"

    def _missing_coordinates_hint(self, missing):
        return (f"{missing} sezioni senza coordinate. Le coordinate vengono lette dai metadati dei DXF "
                "estratti con la v22.1, dal file report_coordinate presente nella cartella dei DXF oppure "
                "dalle sezioni calcolate in questa sessione.")

    def _export_clearance_csv(self, silent=False):
        if not self.clearance_results:
            if not silent:
                messagebox.showwarning("Risultati", "Eseguire prima il calcolo.")
            return None
        out = self.cl_output_var.get().strip() or os.path.join(self.cl_input_var.get(), "ALTEZZE_LIBERE")
        os.makedirs(out, exist_ok=True)
        missing = self._attach_clearance_report_coordinates()
        ctx = {'route': self._effective_route_fields(), 'crs_text': self._session_crs_text()}
        rows = clearance_csv_rows(self.clearance_results, ctx)
        prefix = (self._route_reference() + "_") if self._route_reference() else ""
        path = os.path.join(out, prefix + "riepilogo_altezze_transitabili.csv")
        _pd().DataFrame(rows, columns=[c[0] for c in CLEARANCE_COLUMNS]).to_csv(
            path, index=False, sep=";", decimal=",")
        if missing:
            self._log(self._missing_coordinates_hint(missing), 'warning')
        if not silent:
            self._log(f"Riepilogo salvato in {path}.", 'success')
            messagebox.showinfo("Esportato", "Riepilogo salvato in:\n" + path +
                                (f"\n\nAttenzione: {self._missing_coordinates_hint(missing)}" if missing else ""))
        return path

    def _export_clearance_kml(self):
        """KML: tracciato a gradiente di altezza e nodi critici con altezza, classe e metadati."""
        if not self.clearance_results:
            messagebox.showwarning("KML", "Nessun risultato disponibile.")
            return
        if CRS is None or Transformer is None:
            messagebox.showerror("KML", "Per esportare il KML installare pyproj: pip install pyproj")
            return
        missing = self._attach_clearance_report_coordinates()
        nodes, skipped = [], []
        for order, result in enumerate(self.clearance_results):
            lon, lat = result.get('longitude_wgs84', np.nan), result.get('latitude_wgs84', np.nan)
            if not (np.isfinite(lon) and np.isfinite(lat) and -180 <= lon <= 180 and -90 <= lat <= 90):
                skipped.append(result.get('file', f'risultato_{order + 1}'))
                continue
            vehicle = result.get('vehicle')
            height = float(vehicle[0]) if vehicle and np.isfinite(vehicle[0]) else np.inf
            index = result.get('profile_index')
            try:
                key = int(index) if index is not None and np.isfinite(index) else order
            except TypeError:
                key = order
            nodes.append({'order': key, 'row': order + 1, 'result': result, 'height': height,
                          'lon': float(lon), 'lat': float(lat), 'x': result.get('map_x', np.nan),
                          'y': result.get('map_y', np.nan), 'crit_lon': result.get('critical_lon', np.nan),
                          'crit_lat': result.get('critical_lat', np.nan)})
        nodes.sort(key=lambda node: node['order'])
        source_crs = self._clearance_source_crs()
        if len(nodes) < 2:
            messagebox.showerror("KML", "Coordinate valide insufficienti: servono almeno 2 sezioni georiferite.\n"
                                 f"CRS sorgente: {self._crs_label(source_crs)}\n"
                                 f"Sezioni senza coordinate: {len(skipped)}\n\n"
                                 + self._missing_coordinates_hint(max(missing, len(skipped))))
            return
        route = self._effective_route_fields()
        reference = self._route_reference()
        path = filedialog.asksaveasfilename(
            initialdir=self.cl_output_var.get().strip() or self.cl_input_var.get().strip() or None,
            initialfile=(reference + "_" if reference else "") + "altezze_libere.kml", defaultextension=".kml",
            filetypes=[("KML", "*.kml")])
        if not path:
            return
        critical = [node for node in nodes if np.isfinite(node['height'])]
        lowest = min(critical, key=lambda node: node['height']) if critical else None
        crs_text = next((r.get('crs_text') for r in self.clearance_results if r.get('crs_text')), "") or \
            self._crs_label(source_crs)
        document_items = [(label, text) for label, text in (
            ("Strada", route.get('nome_strada', '')), ("Km iniziale", route.get('km_iniziale', '')),
            ("Km finale", route.get('km_finale', '')), ("Sistema di riferimento", crs_text),
            ("Sezioni georiferite", str(len(nodes))), ("Nodi critici", str(len(critical))),
            ("Altezza libera minima", f"{lowest['height']:.3f} m ({lowest['result'].get('file', '')})"
             if lowest else "nessun ostacolo"),
            ("Esito del mezzo", self._route_verdict_text()),
            ("Generato il", time.strftime('%d/%m/%Y %H:%M')), ("Software", f"{APP_NAME} v{APP_VERSION}"))
            if text]
        title = (route.get('nome_strada') or reference or "Altezze libere") + " - altezze libere"
        xml, runs = build_clearance_kml(nodes, title, {'route': route, 'crs_text': self._session_crs_text()},
                                        document_items)
        try:
            ET.fromstring(xml)
        except ET.ParseError as exc:
            messagebox.showerror("KML", f"Validazione XML fallita: {exc}")
            return
        with open(path, 'w', encoding='utf-8', newline='\n') as stream:
            stream.write(xml)
        self._log(f"KML salvato: {len(nodes)} sezioni, {runs} tratti, {len(critical)} nodi critici con "
                  f"altezza, classe e metadati ({path}).", 'success')
        messagebox.showinfo("KML esportato", f"Sezioni georiferite: {len(nodes)}\nEscluse: {len(skipped)}\n"
                            f"Tratti di tracciato: {runs}\nNodi critici: {len(critical)}\n"
                            f"CRS sorgente: {crs_text}\nFile: {path}")

    # ------------------------------------------------------------------ chiusura
    def _on_closing(self):
        if self._busy:
            if not messagebox.askyesno("Esci", f"È in corso «{self._task_name}». Interrompere e uscire?"):
                return
            self._cancel.set()
        elif not messagebox.askokcancel("Esci", "Vuoi uscire dall'applicazione?"):
            return
        try:
            self._write_settings(SETTINGS_FILE)
        except Exception as exc:
            LOGGER.warning("Impostazioni non salvate: %s", exc)
        self._closing = True
        self.root.quit()
        self.root.destroy()


# =============================================================================
# 5. AVVIO
# =============================================================================
def _enable_windows_dpi_awareness():
    """Testo e grafici nitidi sugli schermi Windows ad alta risoluzione."""
    if not sys.platform.startswith('win'):
        return
    try:
        import ctypes
        try:
            ctypes.windll.shcore.SetProcessDpiAwareness(1)
        except Exception:
            ctypes.windll.user32.SetProcessDPIAware()
    except Exception:
        pass


def main():
    multiprocessing.freeze_support()  # necessario per i processi paralleli negli eseguibili congelati
    setup_file_logging()
    if tk is None:
        print("Tkinter non è disponibile in questa installazione di Python.")
        return 1
    _enable_windows_dpi_awareness()
    root = tk.Tk()

    def report_exception(exc_type, exc_value, exc_tb):
        LOGGER.error("Errore non gestito nell'interfaccia",
                     exc_info=(exc_type, exc_value, exc_tb))
        messagebox.showerror("Errore inatteso", f"{exc_value}\n\nDettagli nel registro: {LOG_FILE}")
    root.report_callback_exception = report_exception
    app = ProfileExtractorApp(root)

    def check_optional_libraries():
        if _get_ezdxf() is None:
            app._log("ezdxf non installato: si leggono solo i DXF generati da questo programma "
                     "(per altri DXF: pip install ezdxf).", 'warning')
        if CRS is None:
            app._log("pyproj non installato: verifica CRS, riproiezione e KML non disponibili "
                     "(pip install pyproj).", 'warning')
    root.after(800, check_optional_libraries)
    root.mainloop()
    return 0


if __name__ == "__main__":
    sys.exit(main())
