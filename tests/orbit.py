"""The physical model of the task, used to simulate tracking data and the truth.

Everything here follows environment/app/docs/SPEC.md: Earth point mass plus J2,
a uniformly rotating Earth (rotation angle theta0 + omega_e * t), WGS84
stations, one-way light time from the satellite to the station.

Orbits are propagated with an adaptive fourth-order Runge-Kutta scheme with
step doubling and local extrapolation, in plain floats, to a tolerance far
below anything the task measures (dev/check_truth.py compares it with an
independent DOP853 integration).
"""

from __future__ import annotations

import math

import numpy as np

MU = 398600.4418            # km^3/s^2
RE = 6378.137               # km, equatorial radius for J2 and WGS84
J2 = 1.08262668e-3
OMEGA_E = 7.2921150e-5      # rad/s
C_LIGHT = 299792.458        # km/s
WGS84_F = 1.0 / 298.257223563
WGS84_E2 = WGS84_F * (2.0 - WGS84_F)


def accel(x, y, z):
    r2 = x * x + y * y + z * z
    r = math.sqrt(r2)
    k = -MU / (r2 * r)
    f = -1.5 * J2 * MU * RE * RE / (r2 * r2 * r)
    s = 5.0 * z * z / r2
    return (k * x + f * x * (1.0 - s), k * y + f * y * (1.0 - s), k * z + f * z * (3.0 - s))


def _deriv(s):
    ax, ay, az = accel(s[0], s[1], s[2])
    return (s[3], s[4], s[5], ax, ay, az)


def _rk4(s, h):
    k1 = _deriv(s)
    k2 = _deriv(tuple(s[i] + 0.5 * h * k1[i] for i in range(6)))
    k3 = _deriv(tuple(s[i] + 0.5 * h * k2[i] for i in range(6)))
    k4 = _deriv(tuple(s[i] + h * k3[i] for i in range(6)))
    return tuple(s[i] + h / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(6))


def propagate(state, t0, times, tol=1e-11):
    """States (x, y, z, vx, vy, vz) at each of the sorted `times` (all >= t0)."""
    s = tuple(float(v) for v in state)
    t = float(t0)
    r = math.sqrt(s[0] ** 2 + s[1] ** 2 + s[2] ** 2)
    h = 0.002 * 2 * math.pi * math.sqrt(r ** 3 / MU)
    out = []
    for target in times:
        while t < target - 1e-12:
            step = min(h, target - t)
            big = _rk4(s, step)
            half = _rk4(_rk4(s, 0.5 * step), 0.5 * step)
            err = max(abs(half[i] - big[i]) for i in range(3)) / 15.0
            if err > tol and step > 1e-3:
                h = step * max(0.2, 0.9 * (tol / err) ** 0.2)
                continue
            s = tuple(half[i] + (half[i] - big[i]) / 15.0 for i in range(6))
            t += step
            if step == h or err < 0.3 * tol:
                h = step * min(4.0, 0.9 * (tol / max(err, 1e-30)) ** 0.2)
        out.append(s)
    return out


def kepler_to_state(a, e, i, raan, argp, nu):
    """Osculating elements (km, -, deg, deg, deg, deg) to an inertial state."""
    i, raan, argp, nu = (math.radians(v) for v in (i, raan, argp, nu))
    p = a * (1 - e * e)
    r = p / (1 + e * math.cos(nu))
    rp = np.array([r * math.cos(nu), r * math.sin(nu), 0.0])
    vp = math.sqrt(MU / p) * np.array([-math.sin(nu), e + math.cos(nu), 0.0])
    cO, sO, ci, si, cw, sw = math.cos(raan), math.sin(raan), math.cos(i), math.sin(i), math.cos(argp), math.sin(argp)
    R = np.array([[cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci, sO * si],
                  [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci, -cO * si],
                  [sw * si, cw * si, ci]])
    return np.concatenate([R @ rp, R @ vp])


def station_ecef(lat_deg, lon_deg, alt_km):
    lat, lon = math.radians(lat_deg), math.radians(lon_deg)
    n = RE / math.sqrt(1 - WGS84_E2 * math.sin(lat) ** 2)
    return np.array([(n + alt_km) * math.cos(lat) * math.cos(lon),
                     (n + alt_km) * math.cos(lat) * math.sin(lon),
                     (n * (1 - WGS84_E2) + alt_km) * math.sin(lat)])


def rot_z(theta):
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


def station_inertial(st, theta0_deg, t):
    """Station position and velocity in the inertial frame at time t."""
    theta = math.radians(theta0_deg) + OMEGA_E * t
    r = rot_z(theta) @ station_ecef(st["lat_deg"], st["lon_deg"], st["alt_km"])
    v = np.array([-OMEGA_E * r[1], OMEGA_E * r[0], 0.0])
    return r, v


def line_of_sight(sat_state, st, theta0_deg, t):
    """Light-time corrected line of sight: (rho vector, relative velocity, station data)."""
    r, v = np.array(sat_state[:3]), np.array(sat_state[3:])
    a = np.array(accel(*sat_state[:3]))
    rs, vs = station_inertial(st, theta0_deg, t)
    tau = np.linalg.norm(r - rs) / C_LIGHT
    for _ in range(4):
        re = r - v * tau + 0.5 * a * tau * tau
        tau = np.linalg.norm(re - rs) / C_LIGHT
    re = r - v * tau + 0.5 * a * tau * tau
    ve = v - a * tau
    return re - rs, ve - vs


def measure(kind, sat_state, st, theta0_deg, t):
    rho, dv = line_of_sight(sat_state, st, theta0_deg, t)
    rng = float(np.linalg.norm(rho))
    u = rho / rng
    if kind == "range":
        return rng
    if kind == "range_rate":
        return float(u @ dv)
    if kind in ("ra", "dec"):
        if kind == "ra":
            return math.degrees(math.atan2(u[1], u[0])) % 360.0
        return math.degrees(math.asin(u[2]))
    theta = math.radians(theta0_deg) + OMEGA_E * t
    ue = rot_z(-theta) @ u
    lat, lon = math.radians(st["lat_deg"]), math.radians(st["lon_deg"])
    east = np.array([-math.sin(lon), math.cos(lon), 0.0])
    north = np.array([-math.sin(lat) * math.cos(lon), -math.sin(lat) * math.sin(lon), math.cos(lat)])
    up = np.array([math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)])
    if kind == "az":
        return math.degrees(math.atan2(ue @ east, ue @ north)) % 360.0
    if kind == "el":
        return math.degrees(math.asin(ue @ up))
    raise ValueError(kind)


KINDS = ("range", "range_rate", "az", "el", "ra", "dec")
GROSS = {"range": (2.0, 30.0), "range_rate": (0.05, 0.5), "az": (0.3, 3.0), "el": (0.3, 3.0),
         "ra": (0.05, 1.0), "dec": (0.05, 1.0)}


def simulate(case):
    """The tracking file the agent's program gets, and the true positions at the prediction times."""
    rng = np.random.default_rng(case["seed"])
    s0 = kepler_to_state(*case["elements"])
    t_end = case["span_h"] * 3600.0
    grid = sorted({float(t) for sen in case["sensors"] for t in np.arange(sen.get("start_s", 0.0), t_end + 1e-9, sen["step_s"])})
    states = dict(zip(grid, propagate(s0, 0.0, grid)))
    stations = case["stations"]
    obs = []
    for sen in case["sensors"]:
        st = stations[sen["station"]]
        windows = sen.get("windows_h")
        for t in np.arange(sen.get("start_s", 0.0), t_end + 1e-9, sen["step_s"]):
            t = float(t)
            if windows and not any(a * 3600 <= t <= b * 3600 for a, b in windows):
                continue
            s = states[t]
            if measure("el", s, st, case["theta0_deg"], t) < sen.get("el_min", 10.0):
                continue
            if rng.random() < sen.get("keep", 1.0):
                for kind in sen["kinds"]:
                    sigma = sen["sigma"][kind]
                    value = measure(kind, s, st, case["theta0_deg"], t) + sigma * rng.standard_normal()
                    if rng.random() < case.get("outliers", 0.0):
                        lo, hi = GROSS[kind]
                        value += rng.choice([-1.0, 1.0]) * rng.uniform(lo, hi)
                    if kind in ("az", "ra"):
                        value %= 360.0
                    obs.append({"t": t, "station": sen["station"], "type": kind,
                                "value": round(value, 9), "sigma": sigma})
    obs.sort(key=lambda o: (o["t"], o["station"], KINDS.index(o["type"])))
    last = max(o["t"] for o in obs)
    predict = [round(last + h * 3600.0, 3) for h in case["predict_h"]]
    truth = [list(s[:3]) for s in propagate(s0, 0.0, predict)]
    data = {"epoch": case.get("epoch", "2026-03-14T00:00:00Z"), "theta0_deg": case["theta0_deg"],
            "stations": stations, "observations": obs, "predict": predict}
    return data, truth
