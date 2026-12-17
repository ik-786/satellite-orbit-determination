"""Orbit determination from raw tracking data, then prediction.

    python od.py tracking.json > prediction.json

1. Initial orbit. Where a station measured range together with two angles,
   each measurement gives a position; a short stretch of one pass is fitted
   with a cubic to get position and velocity. Where there are only angles,
   Gauss's method is applied to three lines of sight of one station's track.
2. Batch least squares (Levenberg-Marquardt) on the six-element state at a
   reference epoch, with the state transition matrix from the variational
   equations. The fit starts on the initial arc and the data window is
   doubled until it covers every observation. At each stage observations
   whose normalised residual is far outside a robust (median-based) scale are
   set aside, so gross errors never pull the orbit.
3. The final state is propagated to the requested times.

Model (SPEC.md): Earth point mass + J2, Earth rotation angle theta0 + w t,
WGS84 stations, one-way light time from satellite to station.
"""

from __future__ import annotations

import json
import math
import sys

import numpy as np

MU = 398600.4418
RE = 6378.137
J2 = 1.08262668e-3
OMEGA_E = 7.2921150e-5
C_LIGHT = 299792.458
F = 1.0 / 298.257223563
E2 = F * (2.0 - F)
DEG = math.pi / 180.0
ANGLES = ("az", "el", "ra", "dec")


# ---------------------------------------------------------------- dynamics

def accel(r):
    x, y, z = r
    r2 = x * x + y * y + z * z
    rn = math.sqrt(r2)
    k = -MU / (r2 * rn)
    f = -1.5 * J2 * MU * RE * RE / (r2 * r2 * rn)
    s = 5.0 * z * z / r2
    return np.array([k * x + f * x * (1 - s), k * y + f * y * (1 - s), k * z + f * z * (3 - s)])


def deriv(y, with_stm):
    x, yy, z = y[0], y[1], y[2]
    r2 = x * x + yy * yy + z * z
    rn = math.sqrt(r2)
    k = -MU / (r2 * rn)
    f = -1.5 * J2 * MU * RE * RE / (r2 * r2 * rn)
    s = 5.0 * z * z / r2
    out = np.empty_like(y)
    out[0], out[1], out[2] = y[3], y[4], y[5]
    out[3] = k * x + f * x * (1 - s)
    out[4] = k * yy + f * yy * (1 - s)
    out[5] = k * z + f * z * (3 - s)
    if with_stm:
        # gravity gradient, J2 included, by central differences of the acceleration
        d = 1e-3
        G = np.empty((3, 3))
        for j in range(3):
            p = [x, yy, z]
            p[j] += d
            ap = accel(p)
            p[j] -= 2 * d
            G[:, j] = (ap - accel(p)) / (2 * d)
        phi = y[6:].reshape(6, 6)
        out[6:24] = phi[3:].ravel()
        out[24:] = (G @ phi[:3]).ravel()
    return out


# Dormand-Prince 5(4)
_C = (0.0, 1 / 5, 3 / 10, 4 / 5, 8 / 9, 1.0, 1.0)
_A = ((),
      (1 / 5,),
      (3 / 40, 9 / 40),
      (44 / 45, -56 / 15, 32 / 9),
      (19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729),
      (9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656),
      (35 / 384, 0.0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84))
_E = (35 / 384 - 5179 / 57600, 0.0, 500 / 1113 - 7571 / 16695, 125 / 192 - 393 / 640,
      -2187 / 6784 + 92097 / 339200, 11 / 84 - 187 / 2100, -1 / 40)


def dp45(y, h, with_stm, k1):
    ks = [k1]
    for i in range(1, 7):
        yi = y.copy()
        for j, a in enumerate(_A[i]):
            if a:
                yi += (h * a) * ks[j]
        ks.append(deriv(yi, with_stm))
    y5 = yi                                   # the 7th stage point is the 5th-order solution
    err = np.zeros(3)
    for j, e in enumerate(_E):
        if e:
            err += e * ks[j][:3]
    return y5, ks[6], float(np.max(np.abs(h * err)))


def propagate(x0, t0, times, with_stm=True, tol=1e-8):
    """States (and STMs) at the given times, forwards or backwards from t0."""
    times = list(times)
    order = sorted(range(len(times)), key=lambda k: times[k])
    y = np.concatenate([x0, np.eye(6).ravel()]) if with_stm else np.array(x0, float)
    result = [None] * len(times)
    rn = np.linalg.norm(x0[:3])
    hmax = 0.02 * 2 * math.pi * math.sqrt(rn ** 3 / MU)
    for direction in (-1, 1):
        idx = [k for k in order if (times[k] - t0) * direction > 0]
        if direction < 0:
            idx = idx[::-1]
        yy, t, h = y.copy(), t0, hmax / 8
        k1 = deriv(yy, with_stm)
        for k in idx:
            target = times[k]
            while (target - t) * direction > 1e-9:
                step = min(h, abs(target - t))
                y_new, k7, err = dp45(yy, direction * step, with_stm, k1)
                if err > tol and step > 1e-3:
                    h = step * max(0.2, 0.9 * (tol / err) ** 0.2)
                    continue
                yy, k1 = y_new, k7
                t += direction * step
                if step >= h * 0.999:
                    h = min(hmax, step * min(4.0, 0.9 * (tol / max(err, 1e-30)) ** 0.2))
            result[k] = yy.copy()
    for k in range(len(times)):
        if result[k] is None:
            result[k] = y.copy()
    return result


# ---------------------------------------------------------------- geometry

def rot_z(theta):
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


class Station:
    def __init__(self, d, theta0):
        lat, lon, h = d["lat_deg"] * DEG, d["lon_deg"] * DEG, d["alt_km"]
        n = RE / math.sqrt(1 - E2 * math.sin(lat) ** 2)
        self.ecef = np.array([(n + h) * math.cos(lat) * math.cos(lon), (n + h) * math.cos(lat) * math.sin(lon),
                              (n * (1 - E2) + h) * math.sin(lat)])
        self.east = np.array([-math.sin(lon), math.cos(lon), 0.0])
        self.north = np.array([-math.sin(lat) * math.cos(lon), -math.sin(lat) * math.sin(lon), math.cos(lat)])
        self.up = np.array([math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)])
        self.theta0 = theta0

    def at(self, t):
        R = rot_z(self.theta0 + OMEGA_E * t)
        r = R @ self.ecef
        return r, np.array([-OMEGA_E * r[1], OMEGA_E * r[0], 0.0]), R

    def los_from_angles(self, t, kinds):
        """Unit line of sight in the inertial frame from az/el or ra/dec."""
        _, _, R = self.at(t)
        if "az" in kinds:
            az, el = kinds["az"] * DEG, kinds["el"] * DEG
            enu = math.cos(el) * math.sin(az) * self.east + math.cos(el) * math.cos(az) * self.north + math.sin(el) * self.up
            return R @ enu
        ra, dec = kinds["ra"] * DEG, kinds["dec"] * DEG
        return np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)])


def predicted(y, st, t, kind):
    """Computed measurement and its partials with respect to the state at the reception time."""
    r, v = y[:3], y[3:6]
    a = accel(r)
    rs, vs, R = st.at(t)
    tau = np.linalg.norm(r - rs) / C_LIGHT
    for _ in range(3):
        tau = np.linalg.norm(r - v * tau + 0.5 * a * tau * tau - rs) / C_LIGHT
    rho = r - v * tau + 0.5 * a * tau * tau - rs
    dv = v - a * tau - vs
    rng = np.linalg.norm(rho)
    u = rho / rng
    H = np.zeros(6)
    if kind == "range":
        H[:3] = u
        return rng, H
    if kind == "range_rate":
        rr = u @ dv
        H[:3] = (dv - rr * u) / rng
        H[3:] = u
        return rr, H
    if kind == "ra":
        q = rho[0] ** 2 + rho[1] ** 2
        H[:3] = np.array([-rho[1], rho[0], 0.0]) / q / DEG
        return math.degrees(math.atan2(rho[1], rho[0])) % 360.0, H
    if kind == "dec":
        dec = math.asin(u[2])
        H[:3] = (np.array([0.0, 0.0, 1.0]) - u[2] * u) / (rng * math.cos(dec)) / DEG
        return math.degrees(dec), H
    E, N, U = R @ st.east, R @ st.north, R @ st.up
    e, n, up = E @ rho, N @ rho, U @ rho
    if kind == "az":
        H[:3] = (n * E - e * N) / (e * e + n * n) / DEG
        return math.degrees(math.atan2(e, n)) % 360.0, H
    el = math.asin(up / rng)
    H[:3] = (U - math.sin(el) * u) / (rng * math.cos(el)) / DEG
    return math.degrees(el), H


def wrap(d, kind):
    return (d + 180.0) % 360.0 - 180.0 if kind in ("az", "ra") else d


# ---------------------------------------------------------------- data

class Obs:
    __slots__ = ("t", "st", "kind", "value", "sigma")

    def __init__(self, t, st, kind, value, sigma):
        self.t, self.st, self.kind, self.value, self.sigma = t, st, kind, value, sigma


def frames(obs):
    """Observations grouped by (time, station): {kind: value}."""
    out = {}
    for o in obs:
        out.setdefault((o.t, o.st), {})[o.kind] = o.value
    return out


def tracks(obs):
    """Per station, runs of frames without a long gap."""
    by_station = {}
    for (t, st) in sorted(frames(obs), key=lambda k: k[0]):
        by_station.setdefault(st, []).append(t)
    out = []
    for st, ts in by_station.items():
        gaps = np.diff(ts)
        step = float(np.median(gaps)) if len(gaps) else 1.0
        run = [ts[0]]
        for a, b in zip(ts, ts[1:]):
            if b - a > 3.5 * step:
                out.append((st, run))
                run = []
            run.append(b)
        out.append((st, run))
    return out


# ---------------------------------------------------------------- initial orbit

def iod_positions(obs, stations):
    """From range + angles: cubic fit of positions over the first usable stretch of a pass."""
    fr = frames(obs)
    for st, ts in sorted(tracks(obs), key=lambda x: x[1][0]):
        usable = [t for t in ts if "range" in fr[(t, st)] and ("az" in fr[(t, st)] or "ra" in fr[(t, st)])]
        usable = [t for t in usable if t - usable[0] <= 900.0] if len([t for t in usable if t - usable[0] <= 900.0]) >= 6 \
            else usable[:6]
        if len(usable) < 5 or usable[-1] - usable[0] > 3600.0:
            continue
        pts = []
        for t in usable:
            k = fr[(t, st)]
            rs, _, _ = stations[st].at(t)
            pts.append(rs + k["range"] * stations[st].los_from_angles(t, k))
        P, T = np.array(pts), np.array(usable)
        tm = T[len(T) // 2]
        keep = np.ones(len(T), bool)
        for _ in range(4):                                  # cubic fit with rejection of gross points
            c = [np.polyfit(T[keep] - tm, P[keep, j], min(3, int(keep.sum()) - 2)) for j in range(3)]
            res = np.linalg.norm(np.column_stack([np.polyval(c[j], T - tm) for j in range(3)]) - P, axis=1)
            scale = 1.4826 * np.median(res[keep]) + 1e-6
            keep = res < 5 * scale + 0.05
        r = np.array([np.polyval(c[j], 0.0) for j in range(3)])
        v = np.array([np.polyval(np.polyder(c[j]), 0.0) for j in range(3)])
        yield tm, np.concatenate([r, v]), (T[0], T[-1])


def iod_gauss(obs, stations, max_span):
    """Gauss's method on three lines of sight of one station's track. Yields every admissible root."""
    fr = frames(obs)
    for st, ts in sorted(tracks(obs), key=lambda x: x[1][0]):
        ts = [t for t in ts if t - ts[0] <= max_span]
        if len(ts) < 5 or ts[-1] - ts[0] < 0.2 * max_span:
            continue
        t1, t2, t3 = ts[0], ts[len(ts) // 2], ts[-1]
        L = [stations[st].los_from_angles(t, fr[(t, st)]) for t in (t1, t2, t3)]
        R = [stations[st].at(t)[0] for t in (t1, t2, t3)]
        tau1, tau3 = t1 - t2, t3 - t2
        tau = tau3 - tau1
        p1, p2, p3 = np.cross(L[1], L[2]), np.cross(L[0], L[2]), np.cross(L[0], L[1])
        D0 = L[0] @ p1
        D = np.array([[R[i] @ p for p in (p1, p2, p3)] for i in range(3)])
        A = (-D[0, 1] * tau3 / tau + D[1, 1] + D[2, 1] * tau1 / tau) / D0
        B = (D[0, 1] * (tau3 ** 2 - tau ** 2) * tau3 / tau + D[2, 1] * (tau ** 2 - tau1 ** 2) * tau1 / tau) / (6 * D0)
        E = R[1] @ L[1]
        a = -(A * A + 2 * A * E + R[1] @ R[1])
        b = -2 * MU * B * (A + E)
        c = -MU * MU * B * B
        for root in np.roots([1, 0, a, 0, 0, b, 0, 0, c]):
            if abs(root.imag) > 1e-6 or root.real < RE + 100:
                continue
            r2 = root.real
            rho1 = ((6 * (D[2, 0] * tau1 / tau3 + D[1, 0] * tau / tau3) * r2 ** 3 + MU * D[2, 0] * (tau ** 2 - tau1 ** 2) * tau1 / tau3)
                    / (6 * r2 ** 3 + MU * (tau ** 2 - tau3 ** 2)) - D[0, 0]) / D0
            rho2 = A + MU * B / r2 ** 3
            rho3 = ((6 * (D[0, 2] * tau3 / tau1 - D[1, 2] * tau / tau1) * r2 ** 3 + MU * D[0, 2] * (tau ** 2 - tau3 ** 2) * tau3 / tau1)
                    / (6 * r2 ** 3 + MU * (tau ** 2 - tau1 ** 2)) - D[2, 2]) / D0
            if min(rho1, rho2, rho3) <= 0:
                continue
            r1v, r2v, r3v = R[0] + rho1 * L[0], R[1] + rho2 * L[1], R[2] + rho3 * L[2]
            f1, f3 = 1 - MU * tau1 ** 2 / (2 * r2 ** 3), 1 - MU * tau3 ** 2 / (2 * r2 ** 3)
            g1, g3 = tau1 - MU * tau1 ** 3 / (6 * r2 ** 3), tau3 - MU * tau3 ** 3 / (6 * r2 ** 3)
            v2 = (-f3 * r1v + f1 * r3v) / (f1 * g3 - f3 * g1)
            yield t2, np.concatenate([r2v, v2]), (t1, t3)


# ---------------------------------------------------------------- estimation

def residuals(x, t0, obs, stations, with_partials=True):
    times = sorted({o.t for o in obs})
    states = dict(zip(times, propagate(x, t0, times, with_stm=with_partials)))
    z = np.empty(len(obs))
    J = np.empty((len(obs), 6)) if with_partials else None
    for k, o in enumerate(obs):
        y = states[o.t]
        val, H = predicted(y, stations[o.st], o.t, o.kind)
        z[k] = wrap(o.value - val, o.kind) / o.sigma
        if with_partials:
            J[k] = H @ y[6:].reshape(6, 6) / o.sigma
    return z, J


def edit(z, use):
    """Observations to keep: normalised residual within 6 robust standard deviations (at least 6 sigma)."""
    scale = max(1.0, 1.4826 * float(np.median(np.abs(z[use] if use.any() else z))))
    keep = np.abs(z) < 6.0 * scale
    return keep if keep.sum() >= 6 else use


def fit(x, t0, obs, stations, outer=6, inner=15):
    """Levenberg-Marquardt on the accepted observations, then re-edit, until the set is stable.

    Returns (state, accepted mask, rms of the accepted normalised residuals)."""
    z, J = residuals(x, t0, obs, stations)
    use = edit(z, np.ones(len(obs), bool))
    for _ in range(outer):
        lam = 1e-3
        for _ in range(inner):
            Ju, zu = J[use], z[use]
            cost = float(zu @ zu)
            A, g = Ju.T @ Ju, Ju.T @ zu
            sc = np.sqrt(np.diag(A)) + 1e-30
            accepted = False
            while lam <= 1e8:
                dx = np.linalg.solve(A / np.outer(sc, sc) + lam * np.eye(6), g / sc) / sc
                x_new = x + dx
                rn = np.linalg.norm(x_new[:3])
                if rn < RE * 0.9 or x_new[3:] @ x_new[3:] / 2 - MU / rn >= 0:
                    lam *= 10
                    continue
                z_new, J_new = residuals(x_new, t0, obs, stations)
                if float(z_new[use] @ z_new[use]) <= cost:
                    accepted = True
                    break
                lam *= 10
            if not accepted:
                break
            x, z, J = x_new, z_new, J_new
            lam = max(lam / 10, 1e-7)
            if np.linalg.norm(dx[:3]) < 1e-4 and np.linalg.norm(dx[3:]) < 1e-7:
                break
        new_use = edit(z, use)
        if np.array_equal(new_use, use):
            break
        use = new_use
    rms = float(np.sqrt(np.mean(z[use] ** 2)))
    return x, use, rms


def determine(data):
    theta0 = data["theta0_deg"] * DEG
    stations = {k: Station(v, theta0) for k, v in data["stations"].items()}
    obs = sorted((Obs(float(o["t"]), o["station"], o["type"], float(o["value"]), float(o["sigma"]))
                  for o in data["observations"]), key=lambda o: o.t)
    candidates = list(iod_positions(obs, stations))[:2]
    if not candidates:
        for span in (900.0, 3600.0, 4 * 3600.0):
            candidates = list(iod_gauss(obs, stations, span))
            if candidates:
                break
    best = None
    for t0, x0, (a, b) in candidates:
        # judge each candidate by how well it carries over to four times its own arc:
        # a short arc can be fitted by a wrong orbit, a longer one cannot
        try:
            x, use, rms = fit(x0, t0, [o for o in obs if a - 1 <= o.t <= b + 1], stations)
            w = max(b - a, 600.0) * 4
            wide = [o for o in obs if a - w - 1 <= o.t <= b + w + 1]
            xw, usew, rmsw = fit(x, t0, wide, stations)
        except (np.linalg.LinAlgError, ValueError, OverflowError, FloatingPointError):
            continue
        score = (-int(usew.sum()) // max(1, len(wide) // 20), rmsw)
        if best is None or score < best[0]:
            best = (score, t0, xw, (a, b))
    if best is None:
        raise SystemExit("no initial orbit")
    _, t0, x, (a, b) = best
    # grow the data window around the initial arc until it holds everything
    width = max(b - a, 600.0)
    lo, hi = a, b
    t_min, t_max = obs[0].t, obs[-1].t
    n_prev = -1
    while True:
        width *= 3
        lo, hi = max(t_min, a - width), min(t_max, b + width)
        window = [o for o in obs if lo - 1 <= o.t <= hi + 1]
        if len(window) != n_prev:
            x, use, rms = fit(x, t0, window, stations)
            n_prev = len(window)
        if lo <= t_min and hi >= t_max:
            break
    return x, t0


def main() -> int:
    data = json.load(open(sys.argv[1]))
    x, t0 = determine(data)
    states = propagate(x, t0, [float(t) for t in data["predict"]], with_stm=False)
    json.dump({"positions": [[float(v) for v in s[:3]] for s in states]}, sys.stdout, indent=1)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
