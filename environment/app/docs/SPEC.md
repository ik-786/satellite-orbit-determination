# Orbit determination from tracking data: specification

## The problem

A satellite has been tracked by ground stations for one or two days. Nobody gives you its orbit:
there are no orbital elements, no TLE and no first guess. From the tracking file alone, your program
must work out the orbit and predict where the satellite will be at later times.

## Physical model

Use exactly this model. The tracking data were generated with it, and predictions are checked against it.

**Frames and time.** Times `t` are seconds after the file's epoch. Positions are in kilometres, in an
Earth-centred inertial frame with its z axis along the Earth's rotation axis. The Earth-fixed frame turns
about z, and at time `t` its rotation angle is

    theta(t) = theta0 + omega_e * t,      omega_e = 7.2921150e-5 rad/s

where `theta0` is given in the file (degrees). A vector in Earth-fixed coordinates is converted to inertial
coordinates by `r_inertial = Rz(theta) r_fixed`, with `Rz(theta) = [[cos, -sin, 0], [sin, cos, 0], [0, 0, 1]]`.

**Gravity.** Earth point mass plus the J2 zonal term, and nothing else (no drag, Sun, Moon or other
harmonics):

    mu = 398600.4418 km^3/s^2,  R_e = 6378.137 km,  J2 = 1.08262668e-3

    a = -mu r / |r|^3 - (3/2) J2 mu R_e^2 / |r|^5 * [ x (1 - 5 z^2/|r|^2),
                                                     y (1 - 5 z^2/|r|^2),
                                                     z (3 - 5 z^2/|r|^2) ]

**Stations.** Each station has a geodetic latitude, longitude and height above the WGS84 ellipsoid
(semi-major axis 6378.137 km, flattening 1/298.257223563). A station is fixed to the Earth, so in the
inertial frame it moves with the Earth's rotation.

**Light time.** Every measurement is taken at its time tag `t` at the station. It sees the satellite where
the satellite was when the light left it, at `t - tau`, where `tau` solves
`c tau = |r_sat(t - tau) - r_station(t)|`, with `c = 299792.458 km/s`. The line of sight is
`rho = r_sat(t - tau) - r_station(t)`.

**Measurements** (all of `rho`, the light-time line of sight above):

| type | meaning | unit |
|---|---|---|
| `range` | `|rho|` | km |
| `range_rate` | `u . (v_sat(t - tau) - v_station(t))`, with `u = rho / |rho|` and both velocities inertial | km/s |
| `az` | azimuth of `rho` in the station's local horizon frame: from geodetic north, positive towards east, 0 to 360 | deg |
| `el` | elevation of `rho` above the local horizon plane (normal to the ellipsoid) | deg |
| `ra` | topocentric right ascension of `rho` in the inertial frame, 0 to 360 | deg |
| `dec` | topocentric declination of `rho` in the inertial frame | deg |

Each measurement carries Gaussian noise with the standard deviation `sigma` given with it. A small number
of measurements are gross errors: they are many sigma wrong and they are **not** marked. There are no
biases, refraction or other effects.

## Input

`od.py` gets one argument, the path of a JSON file:

```json
{
  "epoch": "2026-03-14T00:00:00Z",
  "theta0_deg": 100.0,
  "stations": {"MADRID": {"lat_deg": 40.43, "lon_deg": -4.25, "alt_km": 0.83}, ...},
  "observations": [
    {"t": 1820.0, "station": "MADRID", "type": "range", "value": 1834.20811, "sigma": 0.02},
    {"t": 1820.0, "station": "MADRID", "type": "az", "value": 341.0123, "sigma": 0.02},
    ...
  ],
  "predict": [96420.0, 129000.0, ...]
}
```

The `epoch` is for information only. Measurements taken at the same time by the same station appear as
separate entries with the same `t`. Every requested prediction time is after the last observation, by
up to three days.

## Output

Write to standard output a JSON object with one inertial position (km) for each requested time, in the
same order:

```json
{"positions": [[x, y, z], [x, y, z], ...]}
```

## How a prediction is judged

Each scenario has a tolerance between 0.15 km and 2 km. It is set from what the data can support,
about three to five times the error that a correct least-squares solution of that scenario typically
reaches. The scenario passes only if the distance between every predicted position and the true
position is within its tolerance.

## Environment

* Python 3.11 with numpy. The program runs with the standard library and numpy only. Every module it
  imports must come from one of them, and it cannot start processes or load native libraries.
* Each tracking file must be processed in under 10 minutes on one CPU core.
