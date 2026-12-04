"""Confronto dei motori altezze libere su 200 sezioni stradali sintetiche con verità a terra.

Uso: python tests/benchmark/valuta_motore.py [modulo] [metodo] [int|noint]
Esempio: python tests/benchmark/valuta_motore.py Scarica_point_cloud_LAS_only_v23 "Geometria + intensità" int
"""
import sys, time, collections
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import importlib
from scenari_sintetici import random_suite
mod = sys.argv[1] if len(sys.argv) > 1 else "Scarica_point_cloud_LAS_only_v23"
E = importlib.import_module(mod)
method = sys.argv[2] if len(sys.argv) > 2 else "Automatico da traiettoria"
use_int = (sys.argv[3] == "int") if len(sys.argv) > 3 else True
REQ, MARGIN = 4.5, 0.10
P = dict(xmin=-7.5, xmax=7.5, seed_halfwidth=1.25, cell=0.10, percentile=10, ransac=0.08, max_step=0.12, max_slope=0.20,
         model_tolerance=0.20, gap_cells=2, vehicle_enabled=True, vehicle_width=2.55, margin=0.15,
         vehicle_mode="Posizione ottimale", center_step=0.05, hmin=1.5, hmax=10.0, obstacle_bin=0.10, min_points=2,
         persistence=1, persistence_tolerance=0.5, bridge_gaps=True, bridge_max_gap=1.2, bridge_max_dz=0.18,
         detection_mode=method, required_height=REQ, vertical_margin=MARGIN)
def verdict(h):
    if not np.isfinite(h): return "PASSA"
    return "PASSA" if h - REQ >= MARGIN else ("AL LIMITE" if h >= REQ else "NON PASSA")
suite = random_suite(200)
for mode_name, extra in (("corridoio mezzo, posizione ottimale", {}), ("intero piano bitumato", {"vehicle_enabled": False})):
    p = dict(P, **extra)
    stats = collections.Counter(); over = []; under = []; herr = []; t0 = time.perf_counter()
    fp_heights = []
    for pts, inten, truth in suite:
        try:
            if "intensity" in E.analyze_clearance_points.__code__.co_varnames:
                r = E.analyze_clearance_points(pts, p, "s", intensity=inten if use_int else None)
            else:
                r = E.analyze_clearance_points(pts, p, "s")
        except Exception as exc:
            stats["errore"] += 1; continue
        over.append(max(0, truth["left"] - r["road_left"]) + max(0, r["road_right"] - truth["right"]))
        under.append(max(0, r["road_left"] - truth["left"]) + max(0, truth["right"] - r["road_right"]))
        v = r.get("vehicle"); h = v[0] if v else np.nan
        if v is None:
            stats["senza corridoio"] += 1; continue
        th = truth["true_h"]
        obstacle = truth["obstacle"]
        if p.get("vehicle_enabled", True) and obstacle is not None:   # verità per il corridoio in posizione ottimale
            if obstacle[0] == "ramo":
                th = np.inf          # la corsia opposta resta libera: il mezzo passa
            elif obstacle[0] == "cavo":
                th = obstacle[1] + 0.003 * 2.4 ** 2   # freccia del cavo: punto più vicino del corridoio migliore
        exp_v, got_v = verdict(th), verdict(h)
        if exp_v == got_v: stats["esito corretto"] += 1
        elif exp_v == "PASSA": stats["falso NON PASSA (falso positivo)"] += 1; fp_heights.append(h)
        elif got_v == "PASSA": stats["falso PASSA (pericoloso)"] += 1
        else: stats["esito diverso (limite)"] += 1
        if np.isfinite(th) and np.isfinite(h): herr.append(h - th)
        if not np.isfinite(th) and np.isfinite(h): stats["ostacolo inesistente riportato"] += 1
    n = len(suite)
    print(f"\n== {mod.split('_')[-1]} · {method}{' + intensità' if use_int else ''} · {mode_name}  ({(time.perf_counter()-t0)*1000/n:.0f} ms/sezione)")
    print(f"   piano viabile oltre il bordo reale: medio {np.mean(over):.2f} m, >0,5 m nel {np.mean(np.array(over)>0.5)*100:.0f}% delle sezioni; piano mancante medio {np.mean(under):.2f} m")
    for k in ("esito corretto", "falso NON PASSA (falso positivo)", "falso PASSA (pericoloso)", "esito diverso (limite)", "ostacolo inesistente riportato", "senza corridoio", "errore"):
        if stats[k]: print(f"   {k:34s} {stats[k]:4d}  ({stats[k]/n*100:.0f}%)")
    if fp_heights: print(f"   altezze dei falsi positivi: mediana {np.median(fp_heights):.2f} m, range {np.min(fp_heights):.2f}-{np.max(fp_heights):.2f} m")
    if herr: print(f"   errore altezza ostacoli reali: mediano {np.median(herr):+.3f} m, max |{np.max(np.abs(herr)):.3f}| m")
