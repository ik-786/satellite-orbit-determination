"""Plausible but wrong orbit determination programs, each a small edit of the reference.

Each is what a capable implementation that gets one modelling or estimation
detail wrong produces. scripts/run_local.py builds every variant from
solution/od.py and requires it to score 0.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class WrongSolver:
    name: str
    edits: tuple          # (text in the reference, replacement), each anchor unique
    what: str


WRONG_SOLVERS = [
    WrongSolver("no_light_time",
                (("    tau = np.linalg.norm(r - rs) / C_LIGHT\n    for _ in range(3):\n"
                  "        tau = np.linalg.norm(r - v * tau + 0.5 * a * tau * tau - rs) / C_LIGHT\n",
                  "    tau = 0.0\n"),),
                "models measurements as instantaneous (no light time)"),
    WrongSolver("no_j2",
                (("    f = -1.5 * J2 * MU * RE * RE / (r2 * r2 * rn)\n    s = 5.0 * z * z / r2\n    out = np.empty_like(y)\n",
                  "    f = 0.0\n    s = 5.0 * z * z / r2\n    out = np.empty_like(y)\n"),),
                "propagates with a point-mass Earth"),
    WrongSolver("kepler_prediction",
                (("    x, t0 = determine(data)\n", "    x, t0 = determine(data)\n    globals()['J2'] = 0.0\n"),),
                "fits with J2 but predicts with a point-mass Earth"),
    WrongSolver("solar_day_rotation",
                (("OMEGA_E = 7.2921150e-5", "OMEGA_E = 2 * math.pi / 86400.0"),),
                "rotates the Earth once per solar day instead of the given rate"),
    WrongSolver("station_on_sphere_z",
                (("(n * (1 - E2) + h) * math.sin(lat)", "(n + h) * math.sin(lat)"),),
                "places stations with the wrong z for a geodetic latitude"),
    WrongSolver("geocentric_radec",
                (("    rng = np.linalg.norm(rho)\n    u = rho / rng\n",
                  "    if kind in (\"ra\", \"dec\"):\n        rho = r.copy()\n    rng = np.linalg.norm(rho)\n    u = rho / rng\n"),),
                "treats right ascension and declination as geocentric (no parallax)"),
    WrongSolver("azimuth_from_east",
                (("math.cos(el) * math.sin(az) * self.east + math.cos(el) * math.cos(az) * self.north",
                  "math.cos(el) * math.cos(az) * self.east + math.cos(el) * math.sin(az) * self.north"),
                 ("return math.degrees(math.atan2(e, n)) % 360.0, H", "return math.degrees(math.atan2(n, e)) % 360.0, H"),
                 ("H[:3] = (n * E - e * N) / (e * e + n * n) / DEG", "H[:3] = (e * N - n * E) / (e * e + n * n) / DEG")),
                "measures azimuth counter-clockwise from east"),
    WrongSolver("station_velocity_ignored",
                (("return r, np.array([-OMEGA_E * r[1], OMEGA_E * r[0], 0.0]), R", "return r, np.zeros(3), R"),),
                "leaves the station's velocity out of the range rate"),
    WrongSolver("no_outlier_editing",
                (("    keep = np.abs(z) < 6.0 * scale\n", "    keep = np.abs(z) < np.inf\n"),),
                "fits every observation, gross errors included"),
    WrongSolver("first_arc_only",
                (("        if lo <= t_min and hi >= t_max:\n            break\n", "        break\n"),),
                "stops after fitting the data around the initial arc"),
    WrongSolver("unweighted",
                (("        z[k] = wrap(o.value - val, o.kind) / o.sigma\n", "        z[k] = wrap(o.value - val, o.kind)\n"),
                 ("            J[k] = H @ y[6:].reshape(6, 6) / o.sigma\n", "            J[k] = H @ y[6:].reshape(6, 6)\n")),
                "ignores the measurement sigmas (mixes km and degrees unweighted)"),
]


def apply(source: str, wrong: list[WrongSolver]) -> str:
    for w in wrong:
        for fixed, broken in w.edits:
            if source.count(fixed) != 1:
                raise ValueError(f"{w.name}: anchor found {source.count(fixed)} times: {fixed[:60]!r}")
            source = source.replace(fixed, broken)
    return source
