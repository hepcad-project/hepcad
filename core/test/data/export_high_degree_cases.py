# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Cell-solver cases of degree 6 and 7 per direction with their mpmath truth: freeform_cases_high.txt.

Same format as freeform_cases.txt (research note R's export_cases.py):
  patch <name> <nu> <nv> <h_000 h_001 h_002 h_003 h_010 ...>      homogeneous (w*x, w*y, w*z, w), i-major
  ray <scenario> <case> <x> <patches,comma-separated> ox oy oz dx dy dz <nroots> t...
Scenarios: 'random' and 'tangent' on non-rational graph patches (truth: a polynomial in t), 'revolution', 'tangent'
and 'pole' on rational surfaces of revolution of degree 2 x 6 and 2 x 7, as the converter writes them for revolution
faces (truth: a polynomial in the profile parameter). Usage: python3 export_high_degree_cases.py <output file>
"""
import sys
from math import comb

import mpmath as mp
import numpy as np

mp.mp.dps = 60
R2 = np.sqrt(0.5)


def bernstein(n, t, derivative=False):
    b = np.array([comb(n, i) * t ** i * (1 - t) ** (n - i) for i in range(n + 1)])
    if not derivative:
        return b
    d = np.zeros(n + 1)
    if n > 0:
        lower = bernstein(n - 1, t)
        d[:-1] -= n * lower
        d[1:] += n * lower
    return b, d


def evaluate(H, u, v):
    """Point and first derivatives of a rational patch H (n+1, m+1, 4)."""
    n, m = H.shape[0] - 1, H.shape[1] - 1
    bu, dbu = bernstein(n, u, True)
    bv, dbv = bernstein(m, v, True)
    s = np.einsum('i,j,ijk->k', bu, bv, H)
    su = np.einsum('i,j,ijk->k', dbu, bv, H)
    sv = np.einsum('i,j,ijk->k', bu, dbv, H)
    p = s[:3] / s[3]
    return p, (su[:3] - p * su[3]) / s[3], (sv[:3] - p * sv[3]) / s[3]


def homogeneous(P, W):
    H = np.empty(P.shape[:2] + (4,))
    H[..., :3] = P * W[..., None]
    H[..., 3] = W
    return H


def graph_patch(Z):
    n, m = Z.shape[0] - 1, Z.shape[1] - 1
    P = np.zeros((n + 1, m + 1, 3))
    P[..., 0] = np.linspace(0, 1, n + 1)[:, None]
    P[..., 1] = np.linspace(0, 1, m + 1)[None, :]
    P[..., 2] = Z
    return homogeneous(P, np.ones((n + 1, m + 1)))


def poly_mul(a, b):
    out = [mp.mpf(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def poly_pow(a, k):
    out = [mp.mpf(1)]
    for _ in range(k):
        out = poly_mul(out, a)
    return out


def real_roots(poly):
    """Real roots of a polynomial given lowest coefficient first."""
    poly = list(poly)
    while len(poly) > 1 and abs(poly[-1]) < mp.mpf(10) ** -50:
        poly.pop()
    if len(poly) < 2:
        return []
    return [mp.re(r) for r in mp.polyroots(poly[::-1], maxsteps=800, extraprec=800) if abs(mp.im(r)) < mp.mpf(10) ** -30]


def graph_truth(Z, o, d):
    """Real t with o + t d on z = sum Z_ij B_i(x) B_j(y) over [0, 1]^2."""
    n, m = Z.shape[0] - 1, Z.shape[1] - 1
    o = [mp.mpf(float(x)) for x in o]
    d = [mp.mpf(float(x)) for x in d]
    X, Y, oX, oY = [o[0], d[0]], [o[1], d[1]], [1 - o[0], -d[0]], [1 - o[1], -d[1]]
    poly = [mp.mpf(0)] * (n + m + 2)
    for i in range(n + 1):
        bi = poly_mul(poly_pow(X, i), poly_pow(oX, n - i))
        for j in range(m + 1):
            term = poly_mul(bi, poly_mul(poly_pow(Y, j), poly_pow(oY, m - j)))
            c = mp.mpf(float(Z[i, j])) * comb(n, i) * comb(m, j)
            for k, x in enumerate(term):
                poly[k] -= c * x
    poly[0] += o[2]
    poly[1] += d[2]
    out = []
    for t in real_roots(poly):
        x, y = o[0] + t * d[0], o[1] + t * d[1]
        if 0 <= x <= 1 and 0 <= y <= 1:
            out.append(float(t))
    return sorted(out)


def bernstein_poly(n, j):
    """B_j^n(v) as coefficients in v, lowest first."""
    return [mp.mpf(comb(n, j)) * c for c in poly_mul(poly_pow([mp.mpf(0), mp.mpf(1)], j),
                                                      poly_pow([mp.mpf(1), mp.mpf(-1)], n - j))]


def revolution_patch(r, z, rho=1.0, transpose=False):
    """Quarter arc (degree 2, rational) x profile (r_j, z_j) of degree len - 1 about z, weights rho^j on the profile."""
    arc = [(1., 0., 1.), (1., 1., R2), (0., 1., 1.)]
    m = len(r) - 1
    P = np.zeros((3, m + 1, 3))
    W = np.zeros((3, m + 1))
    for i, (ax, ay, wa) in enumerate(arc):
        for j in range(m + 1):
            P[i, j] = (r[j] * ax, r[j] * ay, z[j])
            W[i, j] = wa * rho ** j
    H = homogeneous(P, W)
    return np.ascontiguousarray(np.transpose(H, (1, 0, 2))) if transpose else H


def revolution_truth(r, z, o, d):
    """Hits of the line with the quarter (x, y >= 0) of the surface of revolution of the polynomial profile."""
    m = len(r) - 1
    o = [mp.mpf(float(x)) for x in o]
    d = [mp.mpf(float(x)) for x in d]
    rv, zv = [mp.mpf(0)] * (m + 1), [mp.mpf(0)] * (m + 1)
    for j in range(m + 1):
        b = bernstein_poly(m, j)
        for k in range(m + 1):
            rv[k] += mp.mpf(float(r[j])) * b[k]
            zv[k] += mp.mpf(float(z[j])) * b[k]
    # t(v) = (z(v) - oz) / dz; r(v)^2 = |(o + t d)_xy|^2
    tv = [(c - (o[2] if k == 0 else 0)) / d[2] for k, c in enumerate(zv)]
    x = [(o[0] if k == 0 else 0) + d[0] * c for k, c in enumerate(tv)]
    y = [(o[1] if k == 0 else 0) + d[1] * c for k, c in enumerate(tv)]
    lhs = poly_mul(rv, rv)
    rhs = [a + b for a, b in zip(poly_mul(x, x), poly_mul(y, y))]
    out = []
    for v in real_roots([a - b for a, b in zip(lhs, rhs)]):
        if not 0 <= v <= 1:
            continue
        t = mp.polyval(tv[::-1], v)
        px, py = o[0] + t * d[0], o[1] + t * d[1]
        if px >= -1e-12 and py >= -1e-12:  # as the note's sphere truth, a hit on the quarter's edge counts
            out.append(float(t))
    return sorted(set(out))


def patch_line(name, H):
    return f'patch {name} {H.shape[0] - 1} {H.shape[1] - 1} ' + ' '.join(repr(float(x)) for x in H.reshape(-1))


def ray_line(scen, case, x, names, o, d, roots):
    nums = ' '.join(repr(float(v)) for v in list(o) + list(d))
    return f'ray {scen} {case} {x!r} {",".join(names)} {nums} {len(roots)} ' + ' '.join(repr(t) for t in roots)


def tangent_ladder(lines, scen, name, H, truth, rng, azimuths, need_z=False):
    for a in range(azimuths):
        u0, v0 = rng.uniform(.3, .7), rng.uniform(.3, .7)
        S, Su, Sv = evaluate(H, u0, v0)
        nrm = np.cross(Su, Sv)
        nrm /= np.linalg.norm(nrm)
        while True:
            phi = rng.uniform(0, 2 * np.pi)
            tau = np.cos(phi) * Su / np.linalg.norm(Su) + np.sin(phi) * Sv / np.linalg.norm(Sv)
            tau -= (tau @ nrm) * nrm
            tau /= np.linalg.norm(tau)
            if not need_z or abs(tau[2]) > 0.2:
                break
        for k in range(1, 15):
            for sign in (-1, +1):
                delta = sign * 10.0 ** (-k)
                o = S + delta * nrm - 1.5 * tau
                lines.append(ray_line(scen, f'{name}_az{a}', delta, [name], o, tau, truth(o, tau)))


def main(out):
    lines = []
    rng = np.random.default_rng(17)
    for n, m in [(6, 6), (7, 7), (6, 3), (2, 7), (7, 1)]:     # random rays on graph patches
        Z = rng.uniform(-0.35, 0.35, (n + 1, m + 1))
        name = f'graph{n}{m}'
        lines.append(patch_line(name, graph_patch(Z)))
        for k in range(30):
            tgt = np.array([rng.uniform(.05, .95), rng.uniform(.05, .95), rng.uniform(-.2, .2)])
            d = rng.normal(size=3)
            if k % 2:
                d[2] *= 0.05
            d /= np.linalg.norm(d)
            lines.append(ray_line('random', name, float(k), [name], tgt - 2.5 * d, d, graph_truth(Z, tgt - 2.5 * d, d)))
    for n in (6, 7):                                          # tangent ladders on domes
        x = np.linspace(0, 1, n + 1)
        Z = 0.6 - 1.2 * ((x[:, None] - 0.5) ** 2 + (x[None, :] - 0.45) ** 2) + 0.05 * np.outer(x, x[::-1])
        name = f'dome{n}'
        H = graph_patch(Z)
        lines.append(patch_line(name, H))
        tangent_ladder(lines, 'tangent', name, H, lambda o, d, Z=Z: graph_truth(Z, o, d), rng, 3)
    profiles = {                                               # surfaces of revolution: (r_j, z_j)
        6: ([1.0, 1.25, 0.8, 1.4, 0.9, 1.3, 1.1], list(np.linspace(-1, 1, 7))),
        7: ([0.9, 1.3, 0.7, 1.5, 0.8, 1.35, 1.0, 1.2], list(np.linspace(-1, 1, 8) + 0.1 * np.sin(np.arange(8)))),
    }
    revs = [('rev26', 6, 1.0, False), ('rev62', 6, 1.0, True), ('rev27', 7, 1.0, False), ('rev72', 7, 1.0, True),
            ('rev26_rho', 6, 10 ** 0.25, False)]
    for name, deg, rho, transpose in revs:
        r, z = profiles[deg]
        H = revolution_patch(r, z, rho, transpose)
        lines.append(patch_line(name, H))
        for k in range(30):
            # aim at a surface point, from outside or inside the surface
            u, v = rng.uniform(0.05, 0.95), rng.uniform(0.05, 0.95)
            S = evaluate(H, *((v, u) if transpose else (u, v)))[0]
            while True:
                d = rng.normal(size=3)
                d /= np.linalg.norm(d)
                if abs(d[2]) > 0.1:
                    break
            o = S - 2.5 * d
            lines.append(ray_line('revolution', name, float(k), [name], o, d, revolution_truth(r, z, o, d)))
        if name in ('rev26', 'rev72'):
            tangent_ladder(lines, 'tangent', name, H, lambda o, d, r=r, z=z: revolution_truth(r, z, o, d), rng, 2,
                           need_z=True)
    # a profile that leaves the axis horizontally: a smooth pole at v = 0, as on a sphere
    r = [0.0, 0.6, 1.1, 0.9, 1.3, 1.0, 1.2]
    z = [1.2, 1.2] + list(np.linspace(0.8, -1, 5))
    H = revolution_patch(r, z)
    lines.append(patch_line('revpole', H))
    for k in [0, 2, 4, 6, 8, 10]:
        for rep in range(6):
            ang = 0.0 if k == 0 else 10.0 ** (-k)
            az = rng.uniform(0.05, np.pi / 2 - 0.05)
            tgt = np.array([ang * np.cos(az), ang * np.sin(az), 1.2])
            d = rng.normal(size=3)
            d[2] = -abs(d[2]) - 0.3
            d /= np.linalg.norm(d)
            o = tgt - 2.0 * d
            lines.append(ray_line('pole', f'pole{rep}', ang, ['revpole'], o, d, revolution_truth(r, z, o, d)))
    with open(out, 'w') as f:
        f.write('# Free-form cell solver cases of degree 6 and 7 with their mpmath truth (export_high_degree_cases.py).\n')
        f.write('\n'.join(lines) + '\n')
    print(sum(1 for l in lines if l.startswith('ray')), 'rays', sum(1 for l in lines if l.startswith('patch')), 'patches')


if __name__ == '__main__':
    main(sys.argv[1])
