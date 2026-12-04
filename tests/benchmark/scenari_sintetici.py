"""Sezioni stradali sintetiche con intensità e verità a terra, per misurare il motore altezze."""
import numpy as np

ASPHALT, MARK, CONCRETE, CURB, GRASS, WALL, VEHICLE, SIGN, TREE, STRUCT, NOISE = 35, 180, 90, 100, 60, 70, 60, 250, 50, 80, 20


def _surface(rng, x0, x1, z_of_x, inten, sigma=0.008, dens=300, isd=0.12):
    n = max(1, int((x1 - x0) * dens))
    x = rng.uniform(x0, x1, n)
    z = z_of_x(x) + rng.normal(0, sigma, n)
    i = inten * (1 - 0.015 * np.abs(x)) * rng.normal(1, isd, n)
    return x, z, i


def _box(rng, x0, x1, z0, z1, n, inten, isd=0.2):
    return rng.uniform(x0, x1, n), rng.uniform(z0, z1, n), inten * rng.normal(1, isd, n)


def make_section(rng, kind="urbano", truck=False, car=False, noise=False, sign=False, tree=False,
                 obstacle=None, guardrail=False):
    """kind: 'urbano' (cordoli+marciapiedi), 'extraurbano' (banchine+erba). obstacle: None|('ponte',h)|('portale',h)|('cavo',h)|('ramo',h)"""
    L, R, crown = -5.25, 1.75, -1.75          # carreggiata a due corsie; traiettoria al centro della corsia destra
    def road_z(x):
        return 100.0 - 0.025 * np.abs(x - crown)
    parts = [_surface(rng, L, R, road_z, ASPHALT)]
    for xm in (L + 0.15, crown, R - 0.15):     # segnaletica: margini e mezzeria
        parts.append(_surface(rng, xm - 0.07, xm + 0.07, road_z, MARK, dens=600))
    zl, zr = road_z(np.array([L]))[0], road_z(np.array([R]))[0]
    if kind == "urbano":
        parts.append(_box(rng, L - 0.02, L + 0.0, zl, zl + 0.15, 40, CURB))                   # faccia cordolo
        parts.append(_box(rng, R - 0.0, R + 0.02, zr, zr + 0.15, 40, CURB))
        parts.append(_surface(rng, L - 2.0, L, lambda x: zl + 0.15 + 0 * x, CONCRETE))       # marciapiedi
        parts.append(_surface(rng, R, R + 2.0, lambda x: zr + 0.15 + 0 * x, CONCRETE))
        parts.append(_box(rng, L - 2.05, L - 2.0, zl, zl + 9.0, 400, WALL))                    # facciate
        parts.append(_box(rng, R + 2.0, R + 2.05, zr, zr + 9.0, 400, WALL))
    elif kind == "raso":   # bordo a raso: area pavimentata liscia alla stessa quota (solo l'intensità la distingue)
        parts.append(_surface(rng, L - 2.5, L, road_z, CONCRETE))
        parts.append(_surface(rng, R, R + 2.5, road_z, CONCRETE))
        parts.append(_box(rng, L - 2.55, L - 2.5, zl, zl + 9.0, 400, WALL))
        parts.append(_box(rng, R + 2.5, R + 2.55, zr, zr + 9.0, 400, WALL))
    else:
        parts.append(_surface(rng, L - 3.0, L, lambda x: zl - 0.0 * x, GRASS, sigma=0.03, isd=0.35))
        parts.append(_surface(rng, R, R + 3.0, lambda x: zr + 0 * x, GRASS, sigma=0.03, isd=0.35))
    if guardrail:
        parts.append(_box(rng, R + 0.30, R + 0.45, zr, zr + 0.75, 120, STRUCT))
    def occlude(x0, x1):   # la strada sotto e dietro il veicolo non è vista dal laser
        parts[0] = tuple(np.asarray(a)[~((parts[0][0] > x0) & (parts[0][0] < x1))] for a in parts[0])
    if truck:   # camion sulla corsia opposta: telaio da 0,9 m, alto 3,6 m
        occlude(-5.0, -2.2)
        parts.append(_box(rng, -4.6, -4.5, road_z(np.array([-4.55]))[0] + 0.9, 103.6, 300, VEHICLE))
        parts.append(_box(rng, -4.6, -2.2, 103.5, 103.6, 300, VEHICLE))
        parts.append(_box(rng, -2.3, -2.2, road_z(np.array([-2.25]))[0] + 0.3, 103.6, 300, VEHICLE))
    if car and not truck:   # auto sulla corsia opposta (il mezzo di rilievo occupa la propria corsia)
        occlude(-4.7, -2.6)
        parts.append(_box(rng, -4.30, -4.20, road_z(np.array([-4.25]))[0] + 0.25, 101.45, 150, VEHICLE))
        parts.append(_box(rng, -4.30, -2.60, 101.40, 101.48, 200, VEHICLE))
        parts.append(_box(rng, -2.70, -2.60, road_z(np.array([-2.65]))[0] + 0.25, 101.45, 150, VEHICLE))
    if noise:
        parts.append((rng.uniform(-6, 3, 25), rng.uniform(101.5, 106, 25), NOISE * rng.normal(1, .3, 25)))
        c = rng.uniform(-1, 1); h = rng.uniform(102.8, 103.8)
        parts.append((c + rng.normal(0, .02, 3), h + rng.normal(0, .02, 3), NOISE * np.ones(3)))
    if sign:    # cartello su palo nel marciapiede/banchina destra, pannello 2,4-3,4 m
        parts.append(_box(rng, R + 0.9, R + 1.0, zr, zr + 3.4, 150, STRUCT))
        parts.append(_box(rng, R + 0.45, R + 1.45, zr + 2.4, zr + 3.4, 400, SIGN, isd=0.1))
    if tree:    # albero oltre il bordo sinistro, chioma a 3,4-6 m sopra marciapiede/erba
        parts.append(_box(rng, L - 1.55, L - 1.25, zl, zl + 3.4, 150, TREE))
        parts.append(_box(rng, L - 3.0, L - 0.25, zl + 3.4, zl + 6.0, 500, TREE, isd=0.5))
    true_h = np.inf
    if obstacle is not None:
        typ, h = obstacle
        if typ == "ponte":
            parts.append(_box(rng, -9, 6, 100 + h, 100 + h + 1.2, 4000, STRUCT))
            parts.append(_box(rng, -8.6, -8.0, 99.5, 100 + h, 500, STRUCT)); parts.append(_box(rng, 4.9, 5.5, 99.5, 100 + h, 500, STRUCT))
        elif typ == "portale":
            parts.append(_box(rng, -6.5, 3.5, 100 + h, 100 + h + 0.5, 900, STRUCT))
        elif typ == "cavo":
            xs = np.arange(-8, 5, 0.25)
            parts.append((xs, 100 + h + 0.003 * xs ** 2, STRUCT * np.ones(len(xs))))
        elif typ == "ramo":   # ramo che sporge sulla corsia destra da un albero oltre il bordo destro
            parts.append(_box(rng, R + 1.2, R + 1.5, zr, zr + h, 150, TREE))
            parts.append(_box(rng, -1.2, R + 1.5, 100 + h, 100 + h + 1.0, 500, TREE, isd=0.5))
        true_h = h
    x = np.concatenate([np.asarray(p[0]) for p in parts if p is not None])
    z = np.concatenate([np.asarray(p[1]) for p in parts if p is not None])
    i = np.clip(np.concatenate([np.asarray(p[2]) for p in parts if p is not None]), 1, 65535)
    return np.column_stack((x, z)), i, {"left": L, "right": R, "true_h": true_h, "obstacle": obstacle}


def random_suite(n=200, seed=0):
    rng = np.random.default_rng(seed)
    suite = []
    for k in range(n):
        kind = ("urbano", "extraurbano", "raso")[k % 3]
        opts = dict(kind=kind, truck=rng.random() < 0.35, car=rng.random() < 0.3, noise=rng.random() < 0.5,
                    sign=rng.random() < 0.4, tree=rng.random() < 0.4, guardrail=(kind == "extraurbano" and rng.random() < 0.6))
        r = rng.random()
        if r < 0.12:
            opts["obstacle"] = ("ponte", float(rng.uniform(4.2, 5.4)))
        elif r < 0.20:
            opts["obstacle"] = ("portale", float(rng.uniform(4.8, 6.0)))
        elif r < 0.26:
            opts["obstacle"] = ("cavo", float(rng.uniform(4.3, 5.5)))
        elif r < 0.32:
            opts["obstacle"] = ("ramo", float(rng.uniform(3.9, 4.8)))
        pts, inten, truth = make_section(np.random.default_rng(1000 + k), **opts)
        truth["opts"] = opts
        suite.append((pts, inten, truth))
    return suite
