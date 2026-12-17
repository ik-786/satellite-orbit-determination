# Determine a satellite's orbit from raw tracking data and predict where it will be

Write `/app/od.py`, an orbit determination program:

```
python /app/od.py tracking.json > prediction.json
```

The tracking file holds one to two days of measurements of one satellite by a few ground stations:
ranges, range rates, azimuth and elevation, or topocentric right ascension and declination, each with
its noise level. It gives no orbit, no orbital elements and no first guess. From the measurements alone,
the program must determine the orbit and predict the satellite's position at the times the file asks
for, up to three days after the last measurement.

`/app/docs/SPEC.md` defines the physical model the data were generated with (frames, Earth rotation,
gravity with J2, station coordinates, light time and each measurement type), the file formats and how a
prediction is judged. `/app/examples` holds one tracking file and the true positions for it.

Your program will be run on other scenarios that you have not seen: low, medium, geostationary and highly
eccentric orbits, radar and optical sensors, single stations and networks. Some measurements are gross
errors, and they are not marked. A scenario passes only if every predicted position is within that
scenario's tolerance of the truth. The tolerances are between 0.15 and 2 km.

Use a single file. During grading it may import only the Python 3.11 standard library and numpy.
