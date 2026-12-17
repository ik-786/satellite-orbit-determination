# satellite-orbit-determination

[![CI](https://github.com/ik-786/satellite-orbit-determination/actions/workflows/ci.yml/badge.svg)](https://github.com/ik-786/satellite-orbit-determination/actions/workflows/ci.yml)
![python](https://img.shields.io/badge/python-3.11-blue) ![format](https://img.shields.io/badge/format-Terminal--Bench%20%2F%20Harbor-lightgrey) ![license](https://img.shields.io/badge/license-MIT-lightgrey)

An agent benchmark task in the [Terminal-Bench](https://www.tbench.ai/) / Harbor format, from aerospace
engineering: write an orbit determination program. It gets one or two days of raw ground-station tracking
of a satellite (ranges, range rates, azimuth/elevation, or topocentric right ascension/declination) and
nothing else: no orbital elements, no TLE, no first guess. It must find the orbit and predict the
satellite's position up to three days after the last measurement, using numpy only.

Every hidden scenario is simulated at grading time from its orbit, stations and seed. The truth is the
same physical model propagated to 1e-5 km (checked in CI against scipy's DOP853), not the output of the
reference solution. A scenario passes only if every predicted position is within its tolerance,
0.15–2 km, which is about three to five times what a correct least-squares solution reaches on it.

## Why it is hard

Orbit determination looks like textbook material: Gauss's method, then least squares. A correct program
for real tracking data has to get many separate things right at once, and each one alone is enough to
miss by kilometres:

- **No first guess.** Radar gives positions; optical sensors give only directions, and Gauss's method on
  three lines of sight can return several roots, some of them wrong. A short arc can be fitted equally
  well by a wrong orbit. It only shows up when the fit is carried to later passes.
- **Frames and stations.** The Earth turns at its sidereal rate, not once per solar day. Stations sit on
  the WGS84 ellipsoid at geodetic latitude. Azimuth is measured from north towards east, in the horizon
  plane normal to the ellipsoid. Right ascension and declination are topocentric: for a geostationary
  satellite, the direction from the station differs from the direction from the Earth's centre by up to about 8°.
- **Light time.** Each measurement sees the satellite where it was a few to about 150 ms earlier. For geostationary
  and highly eccentric orbits, leaving this out moves the orbit by more than the tolerance.
- **J2 dynamics.** Over two days, the Earth's oblateness moves a low orbit by hundreds of kilometres. It
  has to be in the propagator and in the prediction. For a fast-converging fit it also belongs in the
  partial derivatives (state transition matrix).
- **Gross errors.** 1–3 % of the measurements are wrong by many sigma, and they are not marked. They have
  to be found and set aside, while a whole new pass that the current orbit predicts badly must not be.
- **Weights.** Kilometres, km/s and degrees, with sigmas from 1 arcsecond to 20 m, have to be combined
  with the right weights.
- **Numerics.** Prediction over three days needs an accurate integrator on orbits with eccentricity up to
  0.73. A 45-revolution arc needs a least-squares fit that converges robustly from a crude start, within
  the time limit.

## How it is graded

For each hidden scenario, [`tests/test_outputs.py`](tests/test_outputs.py):

1. simulates the tracking file and the true positions with [`tests/orbit.py`](tests/orbit.py) from the
   scenario in [`tests/cases.py`](tests/cases.py): orbit, stations, sensors, noise, gross errors and
   visibility (elevation mask, night windows for optical sensors);
2. runs `/app/od.py tracking.json` through [`tests/sandbox.py`](tests/sandbox.py). Every imported module
   must come from the standard library or numpy, so no astrodynamics package can do the work, and
   processes, ctypes and network are refused;
3. checks that every predicted position is within the scenario's tolerance of the truth.

No tracking file or answer is stored in the repository's tests.

## Hidden scenarios

| scenario | orbit | tracking | span | predicted ahead | tolerance |
|---|---|---|---|---|---|
| `leo_radar_network` | 700 km sun-synchronous | 3 radars: range, az, el | 24 h | 3–48 h | 0.15 km |
| `geo_optical_two_sites` | geostationary at 75° E | 2 telescopes: RA, Dec (1″), nights only | 51 h | 12–72 h | 0.35 km |
| `molniya_mixed` | Molniya, e = 0.72 | radar + telescope | 36 h | 6–48 h | 0.15 km |
| `meo_angles_doppler` | GNSS-like MEO | 4 stations: coarse az/el (0.02°), precise range rate, no range | 24 h | 6–48 h | 2 km |
| `leo_single_radar` | 500 km, 51.6° | one radar, a few passes a day | 48 h | 12–48 h | 0.2 km |
| `gto_equatorial_radars` | GTO, e = 0.73 | 3 equatorial radars | 30 h | 6–36 h | 0.25 km |

All scenarios contain unmarked gross errors (1–3 %). The two angles-only scenarios (`geo`, `meo`) need
Gauss's method or an equivalent; the others can start from radar positions.

## Validation

`python scripts/run_local.py --all` runs the verifier on the reference solution, on no solution and on
11 wrong programs. Each wrong program is the reference with one modelling or estimation mistake
([`validation/wrong_solvers.py`](validation/wrong_solvers.py)). The reference scores 1, and every other
program scores 0.

Largest prediction error in km of each program on each scenario (bold: outside the tolerance):

| program: mistake | `leo_radar_network` (0.15) | `geo_optical_two_sites` (0.35) | `molniya_mixed` (0.15) | `meo_angles_doppler` (2.0) | `leo_single_radar` (0.2) | `gto_equatorial_radars` (0.25) | fails |
|---|---|---|---|---|---|---|---|
| reference | 0.034 | 0.104 | 0.022 | 0.066 | 0.051 | 0.076 | 0 of 6 |
| `no_light_time`: measurements treated as instantaneous | 0.031 | **0.506** | **0.753** | 0.284 | 0.082 | **0.410** | 3 of 6 |
| `no_j2`: point-mass Earth | **257** | **0.541** | **141** | **29.9** | **1181** | **695** | 6 of 6 |
| `kepler_prediction`: J2 in the fit, not in the prediction | **664** | **71.9** | **174** | **30.3** | **1146** | **775** | 6 of 6 |
| `solar_day_rotation`: Earth turns once per 86400 s | **68.0** | **301** | **70.5** | **728** | **348** | **156** | 6 of 6 |
| `station_on_sphere_z`: wrong station z for geodetic latitude | **422** | **22.9** | **154** | **141** | **26.7** | **7.57** | 6 of 6 |
| `geocentric_radec`: no parallax in RA/Dec | 0.034 | **5075** | 0.061 | 0.066 | 0.051 | 0.076 | 1 of 6 |
| `azimuth_from_east`: azimuth counter-clockwise from east | **11743** | (no az) | **timeout** | 0.132 | **13139** | **4496** | 4 of 6 |
| `station_velocity_ignored`: no station velocity in range rate | 0.034 | 0.104 | 0.022 | **3465** | 0.051 | 0.076 | 1 of 6 |
| `no_outlier_editing`: gross errors kept | **3.26** | **12.8** | **2.67** | **195** | **3.21** | **1.78** | 6 of 6 |
| `first_arc_only`: fit stops at the initial arc | **58.3** | **133** | **4.90** | **169** | **328** | **14.0** | 6 of 6 |
| `unweighted`: sigmas ignored | 0.046 | **12.8** | **0.588** | **14.1** | 0.126 | **0.624** | 4 of 6 |

Mistakes that only matter for one kind of sensor are caught by the scenarios that use that sensor:
parallax by the geostationary telescopes, station velocity by the Doppler scenario.

The reference was run on four seeds of every scenario, the graded one and three more (24 tracking
files). Its worst error on each scenario was at most 37 % of the tolerance: 0.034, 0.104, 0.028, 0.732,
0.051 and 0.076 km. `python scripts/run_local.py --matrix` prints the largest error of every program on every
scenario.

## Layout

```text
instruction.md                  the task statement the agent sees
task.toml                       metadata and time limits
environment/Dockerfile          python:3.11-slim with numpy and pytest
environment/app/docs/SPEC.md    the physical model, formats and judging
environment/app/examples/       one tracking file and the true positions
solution/od.py                  reference: IOD (radar positions / Gauss), batch least squares, editing
solution/solve.sh               installs it as /app/od.py
tests/test.sh                   runs the verifier, writes /logs/verifier/reward.txt (1 = pass)
tests/test_outputs.py           simulates each scenario and checks the predictions
tests/orbit.py                  dynamics, stations, light time, measurements, truth propagation
tests/cases.py                  the hidden scenarios and their tolerances
tests/sandbox.py                standard library and numpy only
validation/wrong_solvers.py     the wrong programs, as exact edits of the reference
dev/make_example.py             writes and checks the shipped example
dev/check_truth.py              truth propagator against scipy's DOP853
scripts/run_local.py            runs the task without Docker
```

## Running it

With Docker:

```bash
docker build -t task-env environment
# reference solution, expect 1
docker run --rm -v "$PWD/tests:/tests" -v "$PWD/solution:/solution" task-env \
  bash -c "bash /solution/solve.sh && bash /tests/test.sh; cat /logs/verifier/reward.txt"
# no solution, expect 0
docker run --rm -v "$PWD/tests:/tests" task-env bash -c "bash /tests/test.sh; cat /logs/verifier/reward.txt"
```

Without Docker (Python 3.11, numpy 2.1 and pytest), from the repository root:

```bash
python scripts/run_local.py --oracle
python scripts/run_local.py --solution my_od.py
python scripts/run_local.py --all
python scripts/run_local.py --matrix
```

## Notes

- The scenarios and the reference solution are public in this repository, so the task suits
  demonstration and agent development, not contamination-free evaluation. For a private benchmark, keep
  `tests/`, `solution/` and `validation/` out of any public copy.
- The model is deliberately simpler than operational practice (no drag, third bodies, precession,
  nutation, polar motion or refraction). Because the specification fixes it exactly, the truth is exact,
  and every error comes from the program, not from modelling choices.

## Related

- [building-modal-identification](https://github.com/ik-786/building-modal-identification): identify a
  building's vibration modes from ambient vibration, graded against exact simulated modes.
- [can-dbc-decoder-task](https://github.com/ik-786/can-dbc-decoder-task): decode CAN and J1939 traces
  with a DBC file, checked against cantools.
- [bit-exact-cfd-speedup](https://github.com/ik-786/bit-exact-cfd-speedup): make a Navier-Stokes solver
  4.5x faster with bit-identical output.
- [fortran-fatigue-port](https://github.com/ik-786/fortran-fatigue-port): port a 1990s Fortran fatigue
  program to Python, matching its reports character for character.

## License

MIT
