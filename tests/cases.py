"""The hidden tracking scenarios. Tracking files are simulated at grading time from these."""

RADAR = {"range": 0.02, "az": 0.02, "el": 0.02}          # km, deg, deg
OPTICAL = {"ra": 1.0 / 3600, "dec": 1.0 / 3600}          # 1 arcsecond
DOPPLER_ANGLES = {"az": 0.02, "el": 0.02, "range_rate": 2e-5}

CASES = {
    "leo_radar_network": dict(
        elements=(7078.137, 0.0012, 98.2, 40.0, 75.0, 10.0), theta0_deg=100.0, seed=11,
        stations={"FYLINGDALES": dict(lat_deg=54.36, lon_deg=-0.67, alt_km=0.26),
                  "MADRID": dict(lat_deg=40.43, lon_deg=-4.25, alt_km=0.83),
                  "PERTH": dict(lat_deg=-31.80, lon_deg=115.89, alt_km=0.02)},
        sensors=[dict(station=s, kinds=("range", "az", "el"), sigma=RADAR, step_s=20.0)
                 for s in ("FYLINGDALES", "MADRID", "PERTH")],
        span_h=24.0, outliers=0.02, predict_h=(3, 12, 24, 36, 48), tol_km=0.15),
    "geo_optical_two_sites": dict(
        elements=(42164.2, 0.0003, 0.08, 75.0, 200.0, 30.0), theta0_deg=230.0, seed=22,
        stations={"HANLE": dict(lat_deg=32.78, lon_deg=78.96, alt_km=4.50),
                  "SUTHERLAND": dict(lat_deg=-32.38, lon_deg=20.81, alt_km=1.77)},
        sensors=[dict(station="HANLE", kinds=("ra", "dec"), sigma=OPTICAL, step_s=300.0,
                      windows_h=((13, 23), (37, 47))),
                 dict(station="SUTHERLAND", kinds=("ra", "dec"), sigma=OPTICAL, step_s=300.0,
                      windows_h=((17, 27), (41, 51)))],
        span_h=51.0, outliers=0.01, predict_h=(12, 24, 48, 72), tol_km=0.35),
    "molniya_mixed": dict(
        elements=(26560.0, 0.72, 63.4, 300.0, 270.0, 180.0), theta0_deg=15.0, seed=33,
        stations={"MOSCOW": dict(lat_deg=55.75, lon_deg=37.62, alt_km=0.20),
                  "ZELENCHUK": dict(lat_deg=43.65, lon_deg=41.43, alt_km=2.07)},
        sensors=[dict(station="MOSCOW", kinds=("range", "az", "el"), sigma=RADAR, step_s=300.0),
                 dict(station="ZELENCHUK", kinds=("ra", "dec"), sigma=OPTICAL, step_s=240.0,
                      windows_h=((16, 26),))],
        span_h=36.0, outliers=0.02, predict_h=(6, 12, 24, 48), tol_km=0.15),
    "meo_angles_doppler": dict(
        elements=(26560.0, 0.008, 55.0, 120.0, 40.0, 0.0), theta0_deg=300.0, seed=44,
        stations={"BOULDER": dict(lat_deg=40.01, lon_deg=-105.27, alt_km=1.65),
                  "HARTEBEESTHOEK": dict(lat_deg=-25.89, lon_deg=27.69, alt_km=1.42),
                  "TSUKUBA": dict(lat_deg=36.11, lon_deg=140.09, alt_km=0.07),
                  "KOUROU": dict(lat_deg=5.25, lon_deg=-52.80, alt_km=0.02)},
        sensors=[dict(station=s, kinds=("az", "el", "range_rate"), sigma=DOPPLER_ANGLES, step_s=120.0)
                 for s in ("BOULDER", "HARTEBEESTHOEK", "TSUKUBA", "KOUROU")],
        span_h=24.0, outliers=0.02, predict_h=(6, 12, 24, 48), tol_km=2.0),
    "leo_single_radar": dict(
        elements=(6878.137, 0.0005, 51.6, 200.0, 0.0, 0.0), theta0_deg=45.0, seed=55,
        stations={"CANAVERAL": dict(lat_deg=28.49, lon_deg=-80.58, alt_km=0.01)},
        sensors=[dict(station="CANAVERAL", kinds=("range", "az", "el"), sigma=RADAR, step_s=15.0)],
        span_h=48.0, outliers=0.03, predict_h=(12, 24, 48), tol_km=0.2),
    "gto_equatorial_radars": dict(
        elements=(24421.0, 0.7265, 7.0, 30.0, 178.0, 200.0), theta0_deg=160.0, seed=66,
        stations={"KOUROU": dict(lat_deg=5.25, lon_deg=-52.80, alt_km=0.02),
                  "ASCENSION": dict(lat_deg=-7.95, lon_deg=-14.41, alt_km=0.10),
                  "MALINDI": dict(lat_deg=-2.99, lon_deg=40.19, alt_km=0.01)},
        sensors=[dict(station=s, kinds=("range", "az", "el"), sigma=RADAR, step_s=240.0)
                 for s in ("KOUROU", "ASCENSION", "MALINDI")],
        span_h=30.0, outliers=0.02, predict_h=(6, 12, 24, 36), tol_km=0.25),
}
