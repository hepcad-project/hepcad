# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Cell-solver cases on cells that dimensional reduction answers, with their mpmath truth: freeform_cases_reduced.txt.

Revolution cells: an arc of degree 2 about an axis times a profile (r_j, z_j) with weights beta_j; truth: the profile's
zeros of (dz R)^2 - |Zhat e + dz W q|^2 in the axis frame, then the angle range, in mpmath. Their scenarios add 'flat'
(rays tilted from the plane perpendicular to the axis by 1e-1 to 1e-7).


Same format as freeform_cases.txt (see export_high_degree_cases.py). Extrusion cells: a profile curve swept along a
direction D, every row along the line direction collinear along D, weights a product of a line and a profile factor;
truth: the profile's zeros against the plane of the ray and D, then the line parameter in mpmath. Scenarios: 'random'
(aimed at a surface point from either side), 'tangent' (ladders down to 1e-14 off a surface point), 'parallel' (rays
tilted from D by 1e-1 to 1e-9), 'edge' (aimed at the cell's edges and corners). The optional second file holds thin
cells hit just inside their edges and further reduced shapes (freeform_cases_reduced_edges.txt). Usage:
python3 export_reduced_cases.py <output file> [<edge output file>]
"""
import sys
from math import comb

import mpmath as mp
import numpy as np

from export_high_degree_cases import bernstein_poly, evaluate, homogeneous, patch_line, poly_mul, ray_line, real_roots

mp.mp.dps = 60


def extrusion_patch(profile, profile_w, line_s, line_w, D, line_axis=0):
    """Cell of rows c_j + s_ij D: profile points c_j with weights beta_j, line values s_ij with weights alpha_i."""
    nL, nP = line_s.shape[0] - 1, len(profile) - 1
    P = np.zeros((nL + 1, nP + 1, 3))
    W = np.zeros((nL + 1, nP + 1))
    for i in range(nL + 1):
        for j in range(nP + 1):
            P[i, j] = np.array(profile[j]) + line_s[i, j] * np.array(D)
            W[i, j] = line_w[i] * profile_w[j]
    H = homogeneous(P, W)
    return np.ascontiguousarray(np.transpose(H, (1, 0, 2))) if line_axis == 1 else H


def bpoly(coeffs):
    """sum_j c_j B_j^n(x) as coefficients in x, lowest first, in mpmath."""
    n = len(coeffs) - 1
    out = [mp.mpf(0)] * (n + 1)
    for j, c in enumerate(coeffs):
        for k, b in enumerate(bernstein_poly(n, j)):
            out[k] += c * b
    return out


def mpv(x):
    return [mp.mpf(float(c)) for c in x]


def extrusion_truth(H, line_axis, o, d):
    """Hits of the line o + t d with the extrusion cell H (as written, both parameters in [0, 1])."""
    Hl = np.transpose(H, (1, 0, 2)) if line_axis == 1 else H
    nL, nP = Hl.shape[0] - 1, Hl.shape[1] - 1
    h = [[mpv(Hl[i, j]) for j in range(nP + 1)] for i in range(nL + 1)]
    o, d = mpv(o), mpv(d)
    # D from row 0 to row nL at the profile index with the longest line
    best, D = -1, None
    for j in range(nP + 1):
        a = [h[0][j][k] / h[0][j][3] for k in range(3)]
        b = [h[nL][j][k] / h[nL][j][3] for k in range(3)]
        v = [b[k] - a[k] for k in range(3)]
        L = mp.sqrt(sum(x * x for x in v))
        if L > best:
            best, D = L, [x / L for x in v]
    m = [D[1] * d[2] - D[2] * d[1], D[2] * d[0] - D[0] * d[2], D[0] * d[1] - D[1] * d[0]]
    # profile of row 0 against the plane through the ray spanned by d and D
    f = bpoly([sum(m[k] * (h[0][j][k] - h[0][j][3] * o[k]) for k in range(3)) for j in range(nP + 1)])
    out = []
    for v in real_roots(f):
        if not -mp.mpf(10) ** -12 <= v <= 1 + mp.mpf(10) ** -12:
            continue
        bv = [mp.polyval(bpoly([mp.mpf(1) if k == j else mp.mpf(0) for k in range(nP + 1)])[::-1], v)
              for j in range(nP + 1)]
        rows = []
        for i in range(nL + 1):
            hw = [sum(bv[j] * h[i][j][k] for j in range(nP + 1)) for k in range(4)]
            rows.append(hw)
        C = [rows[0][k] / rows[0][3] - o[k] for k in range(3)]
        cxD = [C[1] * D[2] - C[2] * D[1], C[2] * D[0] - C[0] * D[2], C[0] * D[1] - C[1] * D[0]]
        dxD = [d[1] * D[2] - d[2] * D[1], d[2] * D[0] - d[0] * D[2], d[0] * D[1] - d[1] * D[0]]
        t = sum(a * b for a, b in zip(cxD, dxD)) / sum(b * b for b in dxD)
        s = sum(D[k] * (o[k] + t * d[k]) for k in range(3))
        g = bpoly([rows[i][3] * (sum(D[k] * rows[i][k] for k in range(3)) / rows[i][3] - s) for i in range(nL + 1)])
        for u in real_roots(g):
            if -mp.mpf(10) ** -12 <= u <= 1 + mp.mpf(10) ** -12:
                out.append(float(t))
    return sorted(set(out))


def unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def cells(rng):
    """The extrusion cells: (name, H, line_axis)."""
    out = []
    # a degree-5 profile in x-y swept along z, line of degree 1 along v, as the converter writes extrusion faces
    prof = [(0.0, 0.0, 0.0), (0.2, 0.35, 0.0), (0.4, -0.3, 0.0), (0.6, 0.4, 0.0), (0.8, -0.2, 0.0), (1.0, 0.1, 0.0)]
    out.append(('ext51', extrusion_patch(prof, [1.] * 6, np.array([[0.] * 6, [1.] * 6]), [1., 1.], (0, 0, 1), 1), 1))
    # line along u (degree 1), rational degree-5 profile
    w = [1.0, 0.8, 1.3, 0.7, 1.1, 1.0]
    out.append(('ext15', extrusion_patch(prof, w, np.array([[0.] * 6, [1.5] * 6]), [1., 1.], (0, 0, 1)), 0))
    # line of degree 5 along u with uneven monotone spacing and line weights, rational profile
    s = np.array([[0.0, 0.1, 0.35, 0.5, 0.8, 1.2]] * 6).T + 0.02 * rng.uniform(-1, 1, (6, 6)) * np.array([0, 1, 1, 1, 1, 0])[:, None]
    out.append(('ext55', extrusion_patch(prof, w, s, [1.0, 1.2, 0.9, 1.1, 0.95, 1.0], (0, 0, 1)), 0))
    # degree-7 profile (a wide cell), line along v
    prof7 = [(k / 7, 0.3 * np.sin(2.2 * k), 0.0) for k in range(8)]
    out.append(('ext71', extrusion_patch(prof7, [1.] * 8, np.array([[0.] * 8, [1.] * 8]), [1., 1.], (0, 0, 1), 1), 1))
    # a cubic profile swept along an oblique direction, line along v, not axis aligned
    D = unit((0.3, -0.2, 0.93))
    prof3 = [(0.0, 0.0, 0.0), (0.4, 0.5, -0.1), (0.7, -0.4, 0.05), (1.0, 0.2, 0.0)]
    out.append(('ext31', extrusion_patch(prof3, [1., 1.4, 0.9, 1.], np.array([[0.] * 4, [0.9] * 4]), [1., 1.], D, 1), 1))
    return out


def rotation(axis, angle):
    """Rotation matrix about a unit axis."""
    a = unit(axis)
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K


def revolution_patch(r, z, beta, phi0, phi1, rot=np.eye(3), shift=(0., 0., 0.), angular_axis=0, sub=None):
    """Arc of degree 2 from phi0 to phi1 about the z axis x profile (r_j, z_j) with weights beta_j, then rotated and
    shifted; sub = (a, b) restricts the arc to [a, b] of its parameter, which leaves its end weights unequal."""
    half = 0.5 * (phi1 - phi0)
    arc = [(np.cos(phi0), np.sin(phi0), 1.), (np.cos(phi0 + half) / np.cos(half), np.sin(phi0 + half) / np.cos(half),
                                               np.cos(half)), (np.cos(phi1), np.sin(phi1), 1.)]
    m = len(r) - 1
    H = np.zeros((3, m + 1, 4))
    for i, (cx, cy, wa) in enumerate(arc):
        for j in range(m + 1):
            w = wa * beta[j]
            H[i, j] = (w * r[j] * cx, w * r[j] * cy, w * z[j], w)
    if sub is not None:
        a, b = sub
        for j in range(m + 1):
            pts = [H[i, j].copy() for i in range(3)]
            def split(P, t):
                q = [(1 - t) * P[0] + t * P[1], (1 - t) * P[1] + t * P[2]]
                c = (1 - t) * q[0] + t * q[1]
                return [P[0], q[0], c], [c, q[1], P[2]]
            left, _ = split(pts, b)
            _, mid = split(left, a / b)
            for i in range(3):
                H[i, j] = mid[i]
    P = H[..., :3] / H[..., 3:4]
    P = P @ np.asarray(rot).T + np.asarray(shift)
    H[..., :3] = P * H[..., 3:4]
    return np.ascontiguousarray(np.transpose(H, (1, 0, 2))) if angular_axis == 1 else H


def revolution_truth(spec, o, d):
    """Hits of the line with the cell of spec: in the axis frame, the profile's zeros of
    (dz R)^2 - |Zhat e + dz W q|^2, then the angle range."""
    r, z, beta, phi0, phi1, rot, shift = spec
    rot = np.asarray(rot)
    o = mpv(rot.T @ (np.asarray(o) - np.asarray(shift)))
    d = mpv(rot.T @ np.asarray(d))
    R = bpoly([mp.mpf(float(b)) * mp.mpf(float(x)) for b, x in zip(beta, r)])
    Z = bpoly([mp.mpf(float(b)) * mp.mpf(float(x)) for b, x in zip(beta, z)])
    W = bpoly([mp.mpf(float(b)) for b in beta])
    dz, z0 = d[2], o[2]
    e, q = [d[0], d[1]], [o[0], o[1]]
    Zh = [a - z0 * b for a, b in zip(Z, W)]
    X = [[Zh[k] * e[c] + dz * W[k] * q[c] for k in range(len(W))] for c in range(2)]
    G = [dz * dz * c for c in poly_mul(R, R)]
    for c in range(2):
        for k, x in enumerate(poly_mul(X[c], X[c])):
            G[k] -= x
    out = []
    for v in real_roots(G):
        if not -mp.mpf(10) ** -12 <= v <= 1 + mp.mpf(10) ** -12:
            continue
        t = mp.polyval(Zh[::-1], v) / (mp.polyval(W[::-1], v) * dz)
        px, py = o[0] + t * d[0], o[1] + t * d[1]
        phi = mp.atan2(py, px)
        lo, hi = mp.mpf(phi0), mp.mpf(phi1)
        while phi < lo - mp.pi:
            phi += 2 * mp.pi
        while phi > lo + mp.pi:
            phi -= 2 * mp.pi
        if mp.polyval(R[::-1], v) < 0:
            phi -= mp.pi  # a profile point across the axis lies opposite its arc angle
        while phi < lo - mp.pi:
            phi += 2 * mp.pi
        at_axis = mp.sqrt(px * px + py * py) < mp.mpf(10) ** -12  # a pole: every angle
        if at_axis or lo - mp.mpf(10) ** -12 <= phi <= hi + mp.mpf(10) ** -12:
            out.append(float(t))
    return sorted(set(out))


def revolution_cells():
    """The revolution cells: (name, H, angular axis, spec for the truth)."""
    out = []
    th = np.radians(60.)
    # an elliptical arc profile (rational quadratic) about z, a biquadratic surface of revolution
    er = [1. + 0.3 * np.cos(-th), 1. + 0.3 * 2., 1. + 0.3 * np.cos(th)]
    ez = [0.5 * np.sin(-th), 0., 0.5 * np.sin(th)]
    eb = [1., np.cos(th), 1.]
    spec = (er, ez, eb, 0.3, 0.3 + np.radians(80.), np.eye(3), (0., 0., 0.))
    out.append(('rev22', revolution_patch(er, ez, eb, spec[3], spec[4]), 0, spec))
    # the same profile about a tilted, shifted axis, angular along v
    rot, shift = rotation((0.3, 1., 0.2), 0.7), (0.4, -0.2, 0.3)
    spec = (er, ez, eb, -0.4, -0.4 + np.radians(90.), rot, shift)
    out.append(('rev22t', revolution_patch(er, ez, eb, spec[3], spec[4], rot, shift, 1), 1, spec))
    # a piece of a 120-degree arc, with unequal end weights
    full0, full1 = 0.1, 0.1 + np.radians(120.)
    H = revolution_patch(er, ez, eb, full0, full1, sub=(0.15, 0.8))
    P0, P2 = H[0, 0, :3] / H[0, 0, 3], H[2, 0, :3] / H[2, 0, 3]
    spec = (er, ez, eb, np.arctan2(P0[1], P0[0]), np.arctan2(P2[1], P2[0]), np.eye(3), (0., 0., 0.))
    out.append(('rev22s', H, 0, spec))
    # a polynomial profile of degree 5 over a quarter turn
    r5, z5 = [1.0, 1.3, 0.8, 1.4, 0.9, 1.2], list(np.linspace(-0.8, 0.8, 6))
    spec = (r5, z5, [1.] * 6, 0., np.pi / 2, np.eye(3), (0., 0., 0.))
    out.append(('rev25', revolution_patch(r5, z5, [1.] * 6, 0., np.pi / 2), 0, spec))
    # a rational profile of degree 6 (a wide cell), as the revolution faces the converter writes as 2 x 6
    r6, z6, b6 = [1.0, 1.25, 0.8, 1.4, 0.9, 1.3, 1.1], list(np.linspace(-1, 1, 7)), [1., 1.2, 0.9, 1.1, 1.3, 0.8, 1.]
    spec = (r6, z6, b6, 0.2, 0.2 + np.radians(70.), np.eye(3), (0., 0., 0.))
    out.append(('rev26w', revolution_patch(r6, z6, b6, spec[3], spec[4]), 0, spec))
    # a profile that leaves the axis horizontally: a pole at v = 0
    rp, zp = [0., 0.5, 1.0, 1.2], [1., 1., 0.6, 0.]
    spec = (rp, zp, [1.] * 4, 0., np.pi / 2, np.eye(3), (0., 0., 0.))
    out.append(('revpole3', revolution_patch(rp, zp, [1.] * 4, 0., np.pi / 2), 0, spec))
    return out


def surface_point(H, line_axis, rng, lo=0.05, hi=0.95):
    a, b = rng.uniform(lo, hi), rng.uniform(lo, hi)
    S, Su, Sv = evaluate(H, a, b)
    return S, Su, Sv, (a, b)


def main(out):
    rng = np.random.default_rng(23)
    lines = []
    for name, H, axis in cells(rng):
        lines.append(patch_line(name, H))
        Hl = np.transpose(H, (1, 0, 2)) if axis == 1 else H
        D = unit(Hl[-1, 0, :3] / Hl[-1, 0, 3] - Hl[0, 0, :3] / Hl[0, 0, 3])
        truth = lambda o, d, H=H, axis=axis: extrusion_truth(H, axis, o, d)
        for k in range(30):                                   # random rays aimed at a surface point
            S = surface_point(H, axis, rng)[0]
            d = unit(rng.normal(size=3))
            o = S - (2.5 if k % 2 == 0 else 0.7) * d
            lines.append(ray_line('random', name, float(k), [name], o, d, truth(o, d)))
        for a in range(2):                                    # tangent ladders, the tangent across the lines
            S, Su, Sv, _ = surface_point(H, axis, rng, 0.3, 0.7)
            nrm = unit(np.cross(Su, Sv))
            tau = unit(np.cross(nrm, D)) if a == 0 else unit(np.cross(nrm, D) + 0.5 * D)
            for k in range(1, 15):
                for sign in (-1, +1):
                    delta = sign * 10.0 ** (-k)
                    o = S + delta * nrm - 1.5 * tau
                    lines.append(ray_line('tangent', f'{name}_az{a}', delta, [name], o, tau, truth(o, tau)))
        for k in range(1, 10):                                # rays almost along the extrusion direction
            S = surface_point(H, axis, rng)[0]
            perp = unit(np.cross(D, rng.normal(size=3)))
            d = unit(D + 10.0 ** (-k) * perp)
            o = S - 0.8 * d
            lines.append(ray_line('parallel', name, 10.0 ** (-k), [name], o, d, truth(o, d)))
        for k in range(12):                                   # rays at the edges and corners of the cell
            a, b = [(0., rng.uniform(.1, .9)), (1., rng.uniform(.1, .9)), (rng.uniform(.1, .9), 0.),
                    (rng.uniform(.1, .9), 1.), (0., 0.), (1., 1.)][k % 6]
            S = evaluate(H, a, b)[0]
            d = unit(rng.normal(size=3))
            o = S - 1.3 * d
            lines.append(ray_line('edge', name, float(k), [name], o, d, truth(o, d)))
    rng = np.random.default_rng(29)
    for name, H, axis, spec in revolution_cells():
        lines.append(patch_line(name, H))
        rot = np.asarray(spec[5])
        k = rot @ np.array([0., 0., 1.])                     # the axis direction
        truth = lambda o, d, spec=spec: revolution_truth(spec, o, d)
        for n in range(30):                                   # random rays aimed at a surface point
            S = surface_point(H, axis, rng)[0]
            while True:
                d = unit(rng.normal(size=3))
                if abs(d @ k) > 0.05:
                    break
            o = S - (2.5 if n % 2 == 0 else 0.7) * d
            lines.append(ray_line('random', name, float(n), [name], o, d, truth(o, d)))
        for a in range(2):                                    # tangent ladders
            S, Su, Sv, _ = surface_point(H, axis, rng, 0.3, 0.7)
            nrm = unit(np.cross(Su, Sv))
            while True:
                tau = unit(np.cross(nrm, rng.normal(size=3)))
                if abs(tau @ k) > 0.2:
                    break
            for j in range(1, 15):
                for sign in (-1, +1):
                    delta = sign * 10.0 ** (-j)
                    o = S + delta * nrm - 1.5 * tau
                    lines.append(ray_line('tangent', f'{name}_az{a}', delta, [name], o, tau, truth(o, tau)))
        for j in range(1, 8):                                 # rays almost perpendicular to the axis
            S = surface_point(H, axis, rng)[0]
            flat = unit(np.cross(k, rng.normal(size=3)))
            d = unit(flat + 10.0 ** (-j) * k)
            o = S - 0.8 * d
            lines.append(ray_line('flat', name, 10.0 ** (-j), [name], o, d, truth(o, d)))
        for n in range(12):                                   # rays at the edges and corners of the cell
            a, b = [(0., rng.uniform(.1, .9)), (1., rng.uniform(.1, .9)), (rng.uniform(.1, .9), 0.),
                    (rng.uniform(.1, .9), 1.), (0., 0.), (1., 1.)][n % 6]
            S = evaluate(H, a, b)[0]
            while True:
                d = unit(rng.normal(size=3))
                if abs(d @ k) > 0.05:
                    break
            o = S - 1.3 * d
            lines.append(ray_line('edge', name, float(n), [name], o, d, truth(o, d)))
    with open(out, 'w') as f:
        f.write('# Cases on cells that dimensional reduction answers, with their mpmath truth (export_reduced_cases.py).\n')
        f.write('\n'.join(lines) + '\n')
    print(sum(1 for l in lines if l.startswith('ray')), 'rays', sum(1 for l in lines if l.startswith('patch')), 'patches')


def edge_main(out):
    """Thin cells with hits 1e-7 and 1e-5 inside their edges from near-parallel and flat rays, and the shapes the review
    found untested: an arc of 2.9 rad, a profile across the axis, weights from 0.1 to 10, a profile of degree 7."""
    rng = np.random.default_rng(31)
    lines = []
    prof = [(0.0, 0.0, 0.0), (0.2, 0.35, 0.0), (0.4, -0.3, 0.0), (0.6, 0.4, 0.0), (0.8, -0.2, 0.0), (1.0, 0.1, 0.0)]
    w = [1.0, 0.8, 1.3, 0.7, 1.1, 1.0]
    extrusions = [(f'thinext{L:g}', prof, w, L) for L in (0.2, 0.05, 0.01)]
    extrusions.append(('extw', prof, [1.0, 0.1, 10.0, 0.3, 5.0, 1.0], 0.05))
    for name, pr, pw, L in extrusions:
        H = extrusion_patch(pr, pw, np.array([[0.] * 6, [L] * 6]), [1., 1.], (0, 0, 1))
        lines.append(patch_line(name, H))
        truth = lambda o, d, H=H: extrusion_truth(H, 0, o, d)
        for sine in (1.5e-4, 1e-3):                           # near-parallel rays at points just inside the line ends
            for s in (1e-7, 1 - 1e-7, 1e-5, 1 - 1e-5):
                for v in (0.13, 0.61):
                    for a in range(6):
                        phi = 2 * np.pi * (a + rng.uniform()) / 6
                        S = evaluate(H, s, v)[0]
                        d = np.array([sine * np.cos(phi), sine * np.sin(phi), np.sqrt(1 - sine * sine)])
                        o = S - 0.5 * L * d
                        lines.append(ray_line('parallel', name, sine, [name], o, d, truth(o, d)))
        for k in range(10):                                   # random rays aimed at a surface point
            S = surface_point(H, 0, rng)[0]
            d = unit(rng.normal(size=3))
            lines.append(ray_line('random', name, float(k), [name], S - 0.7 * d, d, truth(S - 0.7 * d, d)))
    th = np.radians(60.)
    er = [1. + 0.3 * np.cos(-th), 1. + 0.3 * 2., 1. + 0.3 * np.cos(th)]
    ez = [0.5 * np.sin(-th), 0., 0.5 * np.sin(th)]
    eb = [1., np.cos(th), 1.]
    revolutions = [('thinrev002', er, ez, eb, 0.02, 'thin'), ('thinrev0005', er, ez, eb, 0.005, 'thin'),
                   ('rev29', er, ez, eb, 2.9, 'full'),
                   ('revaxis', [-0.5, 0.2, 0.9, 1.2], [-0.6, -0.1, 0.3, 0.8], [1.] * 4, np.pi / 2, 'full'),
                   ('revw', [1.0, 1.3, 0.8, 1.4, 0.9, 1.2], list(np.linspace(-0.8, 0.8, 6)),
                    [1.0, 0.1, 10.0, 0.3, 5.0, 1.0], np.radians(70.), 'full'),
                   ('rev27p', [1.0, 1.25, 0.8, 1.4, 0.9, 1.3, 1.0, 1.15], list(np.linspace(-1, 1, 8)),
                    [1., 1.2, 0.9, 1.1, 1.3, 0.8, 1.05, 1.], np.radians(60.), 'full')]
    for name, r, z, beta, arc, kind in revolutions:
        spec = (r, z, beta, 0.1, 0.1 + arc, np.eye(3), (0., 0., 0.))
        H = revolution_patch(r, z, beta, spec[3], spec[4])
        lines.append(patch_line(name, H))
        truth = lambda o, d, spec=spec: revolution_truth(spec, o, d)
        k = np.array([0., 0., 1.])
        if kind == 'thin':
            for dz in (1.5e-4, 1e-3, 1e-2):                   # flat rays at points just inside the arc ends
                for s in (1e-7, 1 - 1e-7):
                    for v in (0.37, 0.61, 0.83):
                        for a in range(6):
                            phi = 2 * np.pi * (a + rng.uniform()) / 6
                            S = evaluate(H, s, v)[0]
                            d = np.array([np.sqrt(1 - dz * dz) * np.cos(phi), np.sqrt(1 - dz * dz) * np.sin(phi), dz])
                            o = S - 0.5 * d
                            lines.append(ray_line('flat', name, dz, [name], o, d, truth(o, d)))
            continue
        for n in range(30):                                   # random rays aimed at a surface point
            S = surface_point(H, 0, rng)[0]
            while True:
                d = unit(rng.normal(size=3))
                if abs(d @ k) > 0.05:
                    break
            o = S - (2.5 if n % 2 == 0 else 0.7) * d
            lines.append(ray_line('random', name, float(n), [name], o, d, truth(o, d)))
        for j in range(1, 8):                                 # rays almost perpendicular to the axis
            S = surface_point(H, 0, rng)[0]
            d = unit(unit(np.cross(k, rng.normal(size=3))) + 10.0 ** (-j) * k)
            lines.append(ray_line('flat', name, 10.0 ** (-j), [name], S - 0.8 * d, d, truth(S - 0.8 * d, d)))
        for n in range(12):                                   # rays at the edges and corners of the cell
            a, b = [(0., rng.uniform(.1, .9)), (1., rng.uniform(.1, .9)), (rng.uniform(.1, .9), 0.),
                    (rng.uniform(.1, .9), 1.), (0., 0.), (1., 1.)][n % 6]
            S = evaluate(H, a, b)[0]
            while True:
                d = unit(rng.normal(size=3))
                if abs(d @ k) > 0.05:
                    break
            lines.append(ray_line('edge', name, float(n), [name], S - 1.3 * d, d, truth(S - 1.3 * d, d)))
    with open(out, 'w') as f:
        f.write('# Thin cells hit near their edges and further reduced shapes, with mpmath truth (export_reduced_cases.py).\n')
        f.write('\n'.join(lines) + '\n')
    print(sum(1 for l in lines if l.startswith('ray')), 'rays', sum(1 for l in lines if l.startswith('patch')), 'patches')


if __name__ == '__main__':
    main(sys.argv[1])
    if len(sys.argv) > 2:
        edge_main(sys.argv[2])
