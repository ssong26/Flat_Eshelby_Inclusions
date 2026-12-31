"""Numerical checks of formulas in the paper. They are not part of the proofs.

1. Formula (slice): eta_E as an integral over directions, against direct integration
   of the kernel over a tilted ellipsoid.
2. Formula (Jint): the integral of P h^{-3} over {F > 0}.
3. Exact form of h^2 - (x0.w)^2 at a point x0 of the edge (proof of (P5)).
4. The law at the edge: d_nu eta_E = c' theta sqrt(2 rho_z Y') (1+o(1)).
5. The formula for B_a eta_E with M_1 (proof of (P1)-(P3)).
6. The sign y d_y eta_E >= 0 for |y| >= 1/2 (sample of points on a long flat ellipsoid).
"""
import sys
import numpy as np

FAIL = []


def report(name, err, tol):
    ok = bool(np.isfinite(err)) and err < tol
    print(f"{'ok  ' if ok else 'FAIL'} {name}: {err:.2e} (tolerance {tol:.0e})")
    if not ok:
        FAIL.append(name)


def unit(v):
    v = np.array(v, float)
    return v / np.linalg.norm(v)


def ghat(w, k, e):
    n2 = (w**2).sum(0)
    return (k * n2 + np.tensordot(e, w, 1) ** 2) / n2**2


def sphere(n):
    x, wx = np.polynomial.legendre.leggauss(n)
    ph = (np.arange(2 * n) + 0.5) * np.pi / n
    s = np.sqrt(1 - x**2)
    o = np.array([np.outer(s, np.cos(ph)), np.outer(s, np.sin(ph)), np.outer(x, np.ones(2 * n))])
    return o, np.outer(wx, np.full(2 * n, np.pi / n))


def check_slice():
    """theta = 1. Direct: polar coordinates around x, radial integral exact."""
    a = np.array([1.0, 0.7, 0.35])
    k, e = 0.4, unit([0.3, -0.5, 0.8])
    o, w = sphere(1200)
    h2 = np.tensordot(a**2, o**2, 1)
    G = ghat(o, k, e)
    err = 0.0
    for x in ([0.2, 0.1, 0.05], [0.5, 0.4, 0.6], [1.3, 0.2, -0.3], [0.1, -1.1, 0.2]):
        x = np.array(x)
        A = np.tensordot(1 / a**2, o**2, 1)
        b = np.tensordot(x / a**2, o, 1)
        disc = b**2 - A * ((x**2 / a**2).sum() - 1)
        q = np.sqrt(np.maximum(disc, 0))
        r1, r2 = np.maximum((-b - q) / A, 0), np.maximum((-b + q) / A, 0)
        T = (w * (disc > 0) * (r2**2 - r1**2) / 2 * (1 + 2 * k - np.tensordot(e, o, 1) ** 2)).sum() / (8 * np.pi)
        p2 = np.tensordot(x, o, 1) ** 2
        c = a.prod() / (8 * np.pi)
        quad = c * (w * G * h2**-1.5 * (h2 - p2)).sum()
        eta = c * (w * G * h2**-1.5 * np.maximum(p2 - h2, 0)).sum()
        err = np.maximum(err, abs(T - quad - eta))
    report("slice formula for eta_E", err, 1e-5)


def check_Jint():
    err = 0.0
    gx, gw = np.polynomial.legendre.leggauss(400)
    for s, lam, Q in [(0.6, 0.5, 0.02), (0.95, 0.4, 0.1), (0.2, 1.3, 0.3), (0.9, 0.05, 0.004)]:
        # F = (s al + lam)^2 - al^2 - Q > 0: an interval, since s < 1
        A, B, C = 1 - s * s, s * lam, lam * lam - Q
        d = B * B + A * C
        al1, al2 = (B - np.sqrt(d)) / A, (B + np.sqrt(d)) / A
        # sinh substitution resolves the width sqrt(Q)
        t1, t2 = np.arcsinh(al1 / np.sqrt(Q)), np.arcsinh(al2 / np.sqrt(Q))
        t = (t1 + t2) / 2 + (t2 - t1) / 2 * gx
        al = np.sqrt(Q) * np.sinh(t)
        num = ((s * al + lam) * (al**2 + Q) ** -1.5 * np.sqrt(Q) * np.cosh(t) * gw).sum() * (t2 - t1) / 2
        ex = 2 / Q * np.sqrt(lam**2 - (1 - s * s) * Q)
        err = np.maximum(err, abs(num / ex - 1))
    report("integral of P h^-3, relative error", err, 1e-9)


def edge_data(a, ph):
    x0 = np.array([a[0] * np.cos(ph), a[1] * np.sin(ph)])
    nu = unit(x0 / np.array(a[:2]) ** 2)
    tau = np.array([-nu[1], nu[0]])
    D2 = (a[0] * np.sin(ph)) ** 2 + (a[1] * np.cos(ph)) ** 2
    h0 = x0 @ nu
    rho_s = D2**1.5 / (a[0] * a[1])
    rho_z = a[2] ** 2 / h0
    return x0, nu, tau, h0, rho_s, rho_z


def check_edge_form():
    rng = np.random.default_rng(1)
    err = 0.0
    for _ in range(200):
        a = rng.uniform(0.05, 1, 3)
        x0, nu, tau, h0, rs, rz = edge_data(a, rng.uniform(0, 6.28))
        ws, wn = rng.normal(size=2)
        w = np.array([*(ws * tau + wn * nu), 1.0])
        lhs = (a**2 * w**2).sum() - (x0 @ w[:2]) ** 2
        rhs = h0 * (rs * ws**2 + rz)
        err = np.maximum(err, abs(lhs - rhs) / (1 + abs(rhs)))
    report("form h^2-(x0.w)^2 at the edge", err, 1e-11)


def dnu_eta(a, ph, Y, k, e):
    """theta = 1; value of d_nu eta_E at x0 + Y nu, z = 0."""
    x0, nu, tau, h0, rs, rz = edge_data(a, ph)
    x = x0 + Y * nu
    xs, xn = x @ tau, x @ nu
    e3 = np.array([e[:2] @ tau, e[:2] @ nu, e[2]])
    # h^2 = h0 (rs ws^2 + rz) + (x0s ws + h0 wn)^2;  p = xs ws + xn wn, xs = x0s, xn = h0 + Y
    lo = np.sqrt(h0 * rz / (xn**2 - h0**2)) * 1e-3
    lg, wl = np.polynomial.legendre.leggauss(3000)
    t = (np.log(lo) + np.log(1e4)) / 2 + (np.log(1e4) - np.log(lo)) / 2 * lg
    wt = wl * (np.log(1e4) - np.log(lo)) / 2
    gx, gw = np.polynomial.legendre.leggauss(60)
    tot = 0.0
    for sgn in (1, -1):
        wn = sgn * np.exp(t)
        # p^2 - h^2 = 2 Y wn xs ws + (xn^2 - h0^2) wn^2 - h0 rs ws^2 - h0 rz
        A, B, C = h0 * rs, Y * wn * xs, (xn**2 - h0**2) * wn**2 - h0 * rz
        d = B * B + A * C
        r = np.sqrt(np.maximum(d, 0)) / A
        ws = B[:] / A + r * gx[:, None]
        p = xs * ws + xn * wn
        h2 = h0 * (rs * ws**2 + rz) + (xs * ws + h0 * wn) ** 2
        G = ghat(np.array([ws, np.broadcast_to(wn, ws.shape), np.ones_like(ws)]), k, e3)
        tot += ((p * wn * h2**-1.5 * G * gw[:, None]).sum(0) * r * wt * abs(wn) * (d > 0)).sum()
    return 2 * a[0] * a[1] * a[2] / (4 * np.pi) * tot


def check_edge_law():
    k = 0.3
    for name, a, ph, Y in [("flat", (1, 0.6, 1e-5), 0.7, 1e-5), ("long flat, middle", (1, 0.01, 1e-7), 1.2, 1e-7),
                           ("long flat, near the end", (1, 0.01, 1e-7), 0.01, 1e-9)]:
        a = np.array(a, float)
        err = 0.0
        for e in (unit([0.3, 0.5, 0.8]), unit([1, 0.2, 0.1]), unit([0, 0, 1])):
            x0, nu, tau, h0, rs, rz = edge_data(a, ph)
            c1 = k + ((e[:2] @ nu) ** 2 + e[2] ** 2) / 2
            err = np.maximum(err, abs(dnu_eta(a, ph, Y, k, e) / (c1 * np.sqrt(2 * rz * Y)) - 1))
        report(f"law at the edge ({name}), relative error", err, 2e-2)


def check_M1():
    """b = 1, B_a eta_E = kappa int F_+ h^-3 M_1 dq, against differentiation of p."""
    eps, k, e = 0.3, 0.4, unit([0.3, -0.5, 0.8])
    x, z = np.array([0.7, 0.5]), 0.5
    n = 1500
    o, w = sphere(n)
    o3 = o[2]
    q = o[:2] / o3
    p = x[0] * q[0] + x[1] * q[1] + z
    h = np.sqrt(q[0] ** 2 + q[1] ** 2 + eps**2)
    F = np.maximum(p**2 - h**2, 0)
    Q3 = np.array([q[0], q[1], np.ones_like(o3)])
    n2, eq = (Q3**2).sum(0), np.tensordot(e, Q3, 1)
    G = (k * n2 + eq**2) / n2**2
    jac = w / abs(o3) ** 3 / 2
    err = 0.0
    for i in range(2):
        G1 = (2 * k * q[i] + 2 * eq * e[i]) / n2**2 - 4 * q[i] * (k * n2 + eq**2) / n2**3
        r = x[i]
        lhs = (jac * 2 * p * (q[i] - r * p) * (F > 0) * h**-3 * G).sum()
        M1 = (r - 3 * p * q[i] / h**2) * G + p * G1
        rhs = (jac * F * h**-3 * M1).sum()
        err = np.maximum(err, abs(lhs - rhs) / (jac * F * h**-3 * G).sum())
    report("formula for B_a eta_E", err, 1e-2)


def check_sign():
    """Both integrals are computed; y and z are in units of the half width of the section."""
    b, w = 0.02, 0.01
    A = np.array([1.0, b, w * b])
    k = 0.2
    lg, wl = np.polynomial.legendre.leggauss(600)
    t, wt = 14 * lg, 14 * wl
    worst, count = np.inf, 0
    for e in (unit([0.2, 0.7, 0.7]), unit([0.1, -0.7, 0.7]), unit([0.6, 0.6, -0.5])):
        for s in (0.0, 0.8):
            aa = b * np.sqrt(1 - s * s)
            for y in (0.5, 0.8, 1.0, 1.3, 3.0, -0.6, -2.0):
                for z in (-0.05, 0.003, 0.02, 0.1):
                    X = np.array([s, y * aa, z * aa])
                    tot = ref = 0.0
                    for sg in (1, -1):
                        oy = sg * np.exp(t)
                        lam = oy * X[1] + X[2]
                        Qq = A[1] ** 2 * oy**2 + A[2] ** 2
                        d = lam**2 - (1 - s * s) * Qq
                        ok = d > 0
                        r = np.sqrt(np.maximum(d, 0)) / (1 - s * s)
                        m = s * lam / (1 - s * s)
                        t1, t2 = np.arcsinh((m - r) / np.sqrt(Qq)), np.arcsinh((m + r) / np.sqrt(Qq))
                        gx, gw = np.polynomial.legendre.leggauss(40)
                        tt = (t1 + t2) / 2 + (t2 - t1) / 2 * gx[:, None]
                        al = np.sqrt(Qq) * np.sinh(tt)
                        P = al * s + lam
                        G = ghat(np.array([al, np.broadcast_to(oy, al.shape), np.ones_like(al)]), k, e)
                        # d alpha = h dt
                        dens = P * oy * (al**2 + Qq) ** -1.0 * G * gw[:, None] * (t2 - t1) / 2
                        v = (dens.sum(0) * abs(oy) * wt * ok)
                        tot += v.sum()
                        ref += abs(v).sum()
                    if ref > 0:
                        count += 1
                        worst = np.minimum(worst, np.sign(y) * tot / ref)
    print(f"     points with contributions: {count}; least value of sign(y) d_y eta_E / absolute integral: {worst:.3f}")
    report("sign of y d_y eta_E, largest violation", float(np.maximum(-worst, 0)), 1e-6)


if __name__ == "__main__":
    check_slice()
    check_Jint()
    check_edge_form()
    check_edge_law()
    check_M1()
    check_sign()
    print("FAIL: " + ", ".join(FAIL) if FAIL else "PASS")
    sys.exit(1 if FAIL else 0)
