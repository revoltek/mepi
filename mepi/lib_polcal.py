"""Models of the polarisation calibrators 3C286 (J1331+3030) and 3C138 (J0521+1638) for CASA setjy 'manual'.

The analytic models are evaluated on the actual frequencies of the MS and converted at run time into the CASA
expansions, so the same code works for UHF, L and the S sub-bands.

Sources
  EVPA (intrinsic, i.e. corrected for ionospheric Faraday rotation), x = log10(nu/GHz):
    Perley, Butler, Greisen, Hugo, Tremou & Willis 2026, arXiv:2603.09001 (preprint), "Correcting Ionospheric Faraday
    Rotation for the VLA and MeerKAT": 3C286 eqs. 9 (0.5-1 GHz) and 10 (1-50 GHz); 3C138 eqs. 11 (0.5-1 GHz) and 12
    (1-4 GHz). VLA 2022/2025 and MeerKAT UHF data, referenced to Venus/Mars; fits better than 0.3 deg.
    The older convention (3C286 = 33 deg below 8 GHz, Perley & Butler 2013) was imposed, not measured, and is
    4-9 deg too high at L-band; at UHF 3C286 rotates from about -6 deg (570 MHz) to +26 deg (1 GHz).
  Fractional polarisation: read by eye from Figs. 12 (3C286) and 13 (3C138) of the same paper (uncertainty
    ~0.2-0.3 % absolute); above 2 GHz for 3C286 from Perley & Butler 2013 (ApJS 206, 16), Table 3. The X-Y phase
    solution depends on the model angle, much less on the model fraction.
  Stokes I: Perley & Butler 2017 (ApJS 230, 7), Table 5, log10 S[Jy] = sum_k a_k log10(nu/GHz)^k.
    3C138 is variable (flares 2002-2010 and 2025): do not use it for the flux scale.

CASA conventions (checked with setjy on a MeerKAT MS, Nov 2026)
  spix:     S = I0 (nu/nu0)^(s0 + s1 log10(nu/nu0) + ...)        (log10, as assumed in lib_mepi.fit_flux_model)
  polindex, polangle: polynomials in (nu - nu0)/nu0; polangle in radians
  rotmeas:  rotation RM (lambda^2 - lambda0^2), i.e. zero at reffreq. An absolute rotation (e.g. ionospheric RM of
            the polcal scan) therefore needs RM*lambda0^2 added to polangle[0]; casa_model() does this.
"""
import numpy as np

C = 299792458.0

# Stokes I, Perley & Butler 2017 Table 5
_PB17 = {'3C286': ([1.2481, -0.4507, -0.1798, 0.0357], (0.05, 50.0)),
         '3C138': ([1.0088, -0.4981, -0.155, -0.010, 0.022], (0.2, 50.0))}

# fractional polarisation [%] vs frequency [GHz]
_PFRAC = {
    '3C286': np.array([[0.554, 2.24], [0.589, 2.54], [0.625, 3.04], [0.659, 3.58], [0.694, 4.25], [0.725, 4.82],
                       [0.757, 5.63], [0.798, 6.27], [0.833, 6.71], [0.870, 7.28], [0.909, 7.75], [0.941, 8.08],
                       [0.983, 8.45], [1.026, 8.86], [1.21, 9.23], [1.45, 9.6], [1.65, 9.9], [1.95, 10.1],
                       [2.45, 10.5], [2.95, 10.8], [3.25, 10.9], [3.75, 11.1], [4.5, 11.3], [5.0, 11.4],
                       [6.5, 11.6], [8.1, 11.9], [15.5, 12.2], [23.3, 12.6], [43.5, 13.2]]),
    '3C138': np.array([[0.545, 2.6], [0.58, 3.2], [0.60, 3.3], [0.62, 3.8], [0.66, 4.1], [0.70, 4.3], [0.74, 4.45],
                       [0.78, 4.5], [0.82, 4.5], [0.86, 4.6], [0.90, 4.75], [0.95, 5.0], [1.00, 5.3], [1.05, 5.75],
                       [1.10, 5.9], [1.20, 6.4], [1.30, 6.75], [1.40, 7.05], [1.50, 7.4], [1.60, 7.6], [1.70, 7.85],
                       [1.80, 8.1], [2.0, 8.7], [2.5, 9.4], [3.0, 9.6], [3.5, 9.6], [4.0, 9.5]]),
}

# validity of the EVPA expressions [GHz]
_EVPA_RANGE = {'3C286': (0.5, 50.0), '3C138': (0.5, 4.0)}

ALIASES = {'J1331+3030': '3C286', '3C286': '3C286', '3c286': '3C286',
           'J0521+1638': '3C138', '3C138': '3C138', '3c138': '3C138'}


def evpa_deg(source, nu_ghz):
    """Intrinsic EVPA [deg] from Perley et al. 2026."""
    nu = np.asarray(nu_ghz, dtype=float)
    x = np.log10(nu)
    if source == '3C286':
        lo = 26.0 + 57.0*x + 615*x**2 + 3790*x**3                       # eq. 9, 0.5-1 GHz
        hi = 26.1 + 17.1*x - 16.1*x**2 + 5.75*x**3                      # eq. 10, 1-50 GHz
    elif source == '3C138':
        lo = -21.9 + 71.1*x - 1435*x**2 - 11110*x**3 - 23190*x**4       # eq. 11, 0.5-1 GHz
        hi = -22.0 + 95.4*x - 340*x**2 + 534*x**3 - 308*x**4            # eq. 12, 1-4 GHz
    else:
        raise ValueError(f'No EVPA model for {source}')
    return np.where(nu < 1.0, lo, hi)


def pfrac(source, nu_ghz):
    """Fractional linear polarisation (0-1), interpolated in log(frequency)."""
    t = _PFRAC[source]
    return np.interp(np.log10(nu_ghz), np.log10(t[:, 0]), t[:, 1]) / 100.0


def stokes_i(source, nu_ghz):
    a, _ = _PB17[source]
    x = np.log10(nu_ghz)
    return 10**sum(c * x**k for k, c in enumerate(a))


def _polyfit_tol(t, y, tol, max_order=10):
    for order in range(1, max_order + 1):
        c = np.polynomial.polynomial.polyfit(t, y, order)
        res = np.max(np.abs(np.polynomial.polynomial.polyval(t, c) - y))
        if res < tol:
            break
    return c, res


def casa_model(cal_name, freqs_hz, iono_rm=0.0):
    """Return the setjy 'manual' parameters for a polarisation calibrator over the given frequencies.

    iono_rm [rad/m2]: ionospheric RM during the calibrator scan, added as an absolute rotation RM*lambda^2.
    The returned dict also contains the maximum fit residuals (EVPA in deg, fraction in %, I in %).
    """
    source = ALIASES[cal_name]
    nu = np.sort(np.asarray(freqs_hz, dtype=float)) / 1e9
    lo, hi = _EVPA_RANGE[source]
    if nu.min() < lo or nu.max() > hi:
        raise ValueError(f'{source}: frequencies {nu.min():.3f}-{nu.max():.3f} GHz outside the model range {lo}-{hi} GHz')
    nu = np.linspace(nu.min(), nu.max(), 400)
    nu0 = 0.5 * (nu.min() + nu.max())
    t = (nu - nu0) / nu0
    ca, res_a = _polyfit_tol(t, np.radians(evpa_deg(source, nu)), np.radians(0.1))
    cp, res_p = _polyfit_tol(t, pfrac(source, nu), 0.0005)
    # spix: log10(S/S0) = log10(nu/nu0) * (s0 + s1 L + s2 L^2 + ...), L = log10(nu/nu0)
    L = np.log10(nu / nu0)
    S0 = float(stokes_i(source, nu0))
    m = np.abs(L) > 1e-6
    cs = np.polynomial.polynomial.polyfit(L[m], np.log10(stokes_i(source, nu[m]) / S0) / L[m], 3)
    S_fit = S0 * (nu / nu0)**np.polynomial.polynomial.polyval(L, cs)
    res_i = np.max(np.abs(S_fit / stokes_i(source, nu) - 1))
    polangle = [float(v) for v in ca]
    polangle[0] += iono_rm * (C / (nu0 * 1e9))**2      # CASA rotmeas is relative to reffreq
    return {'source': source, 'fluxdensity': [S0, 0, 0, 0], 'spix': [float(v) for v in cs],
            'reffreq': f'{nu0 * 1e9:.1f}Hz', 'polindex': [float(v) for v in cp], 'polangle': polangle,
            'rotmeas': float(iono_rm), 'res_evpa_deg': float(np.degrees(res_a)), 'res_pfrac_pct': float(100 * res_p),
            'res_I_pct': float(100 * res_i), 'nu_range_GHz': (float(nu.min()), float(nu.max()))}



def measure_rotation(ms_file, field, nbins=40, max_rows=8000):
    """Angle of the calibrated polcal (CORRECTED_DATA) minus its model (MODEL_DATA), fitted as a + RM lambda^2.

    Cross-correlations of `field` (<= max_rows rows) are vector-averaged in nbins frequency bins; with linear feeds
    and parallactic angle applied Q = (XX-YY)/2 and U = Re(XY+YX)/2. Weighted by the model polarised flux.
    Returns (RM [rad/m2], RM error, a [deg], a error).
    """
    from casatools import table
    def col(sub, name):
        t = table(f'{ms_file}/{sub}'); v = t.getcol(name); t.close(); return v
    fid = list(col('FIELD', 'NAME')).index(field)
    freq = col('SPECTRAL_WINDOW', 'CHAN_FREQ')[:, 0]
    edges = np.linspace(0, len(freq), nbins, endpoint=False).astype(int)
    nu = np.add.reduceat(freq, edges) / np.diff(np.append(edges, len(freq)))
    tb = table(ms_file); sel = tb.query(f'FIELD_ID=={fid} && ANTENNA1!=ANTENNA2')
    step = max(1, sel.nrows() // max_rows)
    good = ~sel.getcol('FLAG', 0, -1, step)
    qu = {}
    for c in ('MODEL_DATA', 'CORRECTED_DATA'):
        d = np.add.reduceat(np.where(good, sel.getcol(c, 0, -1, step), 0).sum(axis=2), edges, axis=1)   # (4, nbins)
        qu[c] = (d[0] - d[3]).real, (d[1] + d[2]).real                                                   # Q, U
    sel.close(); tb.close()
    (qm, um), (qc, uc) = qu['MODEL_DATA'], qu['CORRECTED_DATA']
    dchi = np.degrees(np.angle((qc + 1j * uc) * (qm - 1j * um))) / 2
    ok = np.isfinite(dchi) & (np.hypot(qm, um) > 0)
    (rm, a), cov = np.polyfit((C / nu[ok]) ** 2, dchi[ok], 1, w=np.hypot(qm, um)[ok], cov=True)
    return np.radians(rm), np.radians(np.sqrt(cov[0, 0])), a, np.sqrt(cov[1, 1])
