"""Lunisolar vertical tidal acceleration at a point on a rigid Earth (no Love numbers).
Moon: Meeus ch.47 main periodic terms. Sun: Meeus ch.25 low precision.
Returns uGal; sign: positive = tidal acceleration upward (reduces measured g).
Only the time course matters for this analysis."""
import numpy as np

D2R = np.pi / 180
GM_MOON = 4.9028e12      # m^3/s^2
GM_SUN = 1.32712e20
R_E = 6.371e6

def jd_from_unix(t):  # seconds since 1970-01-01 UTC
    return t / 86400.0 + 2440587.5

def moon_pos(jd):
    T = (jd - 2451545.0) / 36525
    Lp = 218.3164477 + 481267.88123421 * T
    D = 297.8501921 + 445267.1114034 * T
    M = 357.5291092 + 35999.0502909 * T
    Mp = 134.9633964 + 477198.8675055 * T
    F = 93.2720950 + 483202.0175233 * T
    E = 1 - 0.002516 * T
    d, m, mp, f = D * D2R, M * D2R, Mp * D2R, F * D2R
    # longitude (1e-6 deg) and distance (1e-3 km) terms: (D, M, M', F, sl, sr)
    LR = [(0,0,1,0,6288774,-20905355),(2,0,-1,0,1274027,-3699111),(2,0,0,0,658314,-2955968),
          (0,0,2,0,213618,-569925),(0,1,0,0,-185116,48888),(0,0,0,2,-114332,-3149),
          (2,0,-2,0,58793,246158),(2,-1,-1,0,57066,-152138),(2,0,1,0,53322,-170733),
          (2,-1,0,0,45758,-204586),(0,1,-1,0,-40923,-129620),(1,0,0,0,-34720,108743),
          (0,1,1,0,-30383,104755),(2,0,0,-2,15327,10321),(0,0,1,2,-12528,0),
          (0,0,1,-2,10980,79661),(4,0,-1,0,10675,-34782),(0,0,3,0,10034,-23210),
          (4,0,-2,0,8548,-21636),(2,1,-1,0,-7888,24208),(2,1,0,0,-6766,30824),
          (1,0,-1,0,-5163,-8379),(1,1,0,0,4987,-16675),(2,-1,1,0,4036,-12831),
          (2,0,2,0,3994,-10445),(4,0,0,0,3861,-11650),(2,0,-3,0,3665,14403),
          (0,1,-2,0,-2689,-7003),(2,0,-1,2,-2602,0),(2,-1,-2,0,2390,10056),
          (1,0,1,0,-2348,6322),(2,-2,0,0,2236,-9884)]
    B = [(0,0,0,1,5128122),(0,0,1,1,280602),(0,0,1,-1,277693),(2,0,0,-1,173237),
         (2,0,-1,1,55413),(2,0,-1,-1,46271),(2,0,0,1,32573),(0,0,2,1,17198),
         (2,0,1,-1,9266),(0,0,2,-1,8822),(2,-1,0,-1,8216),(2,0,-2,-1,4324),(2,0,1,1,4200)]
    sl = np.zeros_like(jd); sr = np.zeros_like(jd); sb = np.zeros_like(jd)
    for a, b_, c, e, l, r in LR:
        arg = a*d + b_*m + c*mp + e*f
        ef = E ** abs(b_)
        sl += l * ef * np.sin(arg); sr += r * ef * np.cos(arg)
    for a, b_, c, e, l in B:
        sb += l * E ** abs(b_) * np.sin(a*d + b_*m + c*mp + e*f)
    lon = (Lp + sl / 1e6) * D2R
    lat = (sb / 1e6) * D2R
    dist = (385000.56 + sr / 1000) * 1000.0  # m
    return lon, lat, dist, T

def sun_pos(jd):
    T = (jd - 2451545.0) / 36525
    L0 = 280.46646 + 36000.76983 * T
    M = (357.52911 + 35999.05029 * T) * D2R
    e = 0.016708634 - 0.000042037 * T
    C = (1.914602 - 0.004817 * T) * np.sin(M) + 0.019993 * np.sin(2*M) + 0.000289 * np.sin(3*M)
    lon = (L0 + C) * D2R
    nu = M + C * D2R
    R = 1.000001018 * (1 - e**2) / (1 + e * np.cos(nu)) * 1.495978707e11
    return lon, np.zeros_like(jd), R, T

def ecl_to_eq(lon, lat, T):
    eps = (23.439291 - 0.0130042 * T) * D2R
    ra = np.arctan2(np.sin(lon)*np.cos(eps) - np.tan(lat)*np.sin(eps), np.cos(lon))
    dec = np.arcsin(np.sin(lat)*np.cos(eps) + np.cos(lat)*np.sin(eps)*np.sin(lon))
    return ra, dec

def gmst(jd):
    T = (jd - 2451545.0) / 36525
    return ((280.46061837 + 360.98564736629*(jd - 2451545.0) + 0.000387933*T*T) % 360) * D2R

def tide_ugal(unix_t, lat_deg, lon_deg):
    """unix_t: 1-D array; lat/lon scalars or arrays broadcastable as (sites,1)."""
    jd = jd_from_unix(np.asarray(unix_t, float))
    th = gmst(jd)
    phi = np.asarray(lat_deg)[..., None] * D2R
    lam = np.asarray(lon_deg)[..., None] * D2R
    out = 0.0
    for pos, GM in ((moon_pos, GM_MOON), (sun_pos, GM_SUN)):
        lon, lat, dist, T = pos(jd)
        ra, dec = ecl_to_eq(lon, lat, T)
        H = th + lam - ra
        cz = np.sin(phi)*np.sin(dec) + np.cos(phi)*np.cos(dec)*np.cos(H)
        r = R_E
        g2 = GM * r / dist**3 * (3*cz**2 - 1)
        g3 = 1.5 * GM * r**2 / dist**4 * (5*cz**3 - 3*cz)
        out = out + g2 + g3
    return out * 1e8  # m/s^2 -> uGal

def moon_elongation(unix_t):
    jd = jd_from_unix(np.asarray(unix_t, float))
    ml, mb, _, T = moon_pos(jd); sl, _, _, _ = sun_pos(jd)
    return np.mod(ml - sl, 2*np.pi)   # 0 = new, pi = full (ecliptic longitude difference)
