import os, glob
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit
import astropy.units as u
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
import casatasks as casa
from casatools import msmetadata
from mepi import lib_log

log = lib_log.log

#### Functions needed for J0408-6545 from https://skaafrica.atlassian.net/wiki/spaces/ESDKB/pages/1481408634/Flux+and+bandpass+calibration
def casa_flux_model(lnunu0, iref, *args):
    """
    Compute model:
    iref * 10**lnunu0 ** (args[0] + args[1] * lnunu0 + args[1] * lnunu0 ** 2 + args[0] * lnunu0 ** 3)
    """
    exponent = np.sum([arg * (lnunu0 ** (power))
                       for power, arg in enumerate(args)], axis=0)
    return iref * (10**lnunu0) **(exponent)

def fit_flux_model(nu, s, nu0, sigma, sref, order=5):
    """
    Fit a flux model of given order from :
    S = fluxdensity *(freq/reffreq)**(spix[0]+spix[1]*log(freq/reffreq)+..)
    Very rarely, the requested fit fails, in which case fall
    back to a lower order, iterating until zeroth order. If all
    else fails return the weighted mean of the components.
    Finally convert the fitted parameters to a
    katpoint FluxDensityModel:
    log10(S) = a + b*log10(nu) + c*log10(nu)**2 + ...
    Parameters
    ----------
    nu : np.ndarray
        Frequencies to fit in Hz
    s : np.ndarray
        Flux densities to fit in Jy
    nu0 : float
        Reference frequency in Hz
    sigma : np.ndarray
        Errors of s
    sref : float
        Initial guess for the value of s at nu0
    order : int (optional)
        The desired order of the fitted flux model (1: SI, 2: SI + Curvature ...)
    """

    init = [sref, -0.7] + [0] * (order - 1)
    lnunu0 = np.log10(nu/nu0)
    for fitorder in range(order, -1, -1):
        try:
            popt, _ = curve_fit(casa_flux_model, lnunu0, s, p0=init[:fitorder + 1], sigma=sigma)
        except RuntimeError:
            print("Fitting flux model of order %d to CC failed. Trying lower order fit." %
                           (fitorder,))
        else:
            coeffs = np.pad(popt, ((0, order - fitorder),), "constant")
            return [nu0] +  coeffs.tolist()
    # Give up and return the weighted mean
    coeffs = [np.average(s, weights=1./(sigma**2))] + [0] * order
    return [nu0]+  coeffs.tolist()

def convert_flux_model(nu=None, a=1, b=0, c=0, d=0, Reffreq=1.0e9):
    """
    Convert a flux model from the form:
    log10(S) = a + b*log10(nu) + c*log10(nu)**2 + ...
    to an ASA style flux model in the form:
    S = fluxdensity *(freq/reffreq)**(spix[0]+spix[1]*log(freq/reffreq)+..)
    Parameters
    ----------
    nu : np.ndarray
        Frequencies to fit in Hz
    a,b,c,d : float
        parameters of a log flux model.
    Reffreq : float
        Reference frequency in Hz
    returns :
    reffreq,fluxdensity,spix[0],spix[1],spix[2]
    """
    if nu is None:
        nu = np.linspace(0.9, 2, 200) * 1e9
    MHz = 1e6
    S = 10**(a + b*np.log10(nu/MHz) + c*np.log10(nu/MHz)**2 + d*np.log10(nu/MHz)**3)
    return fit_flux_model(nu, S, Reffreq, np.ones_like(nu), sref=1, order=3)

def print_flags(vis):
    ##############
    # Print flagging summary
    ##############
    s = casa.flagdata(vis=vis, mode='summary', spwchan=True)
    # Print per-antenna flags on one line
    ant_flags = ', '.join([f"{ant}: {100.0*info.get('flagged', 0)/info.get('total', 0):.1f}%" 
                           for ant, info in s['antenna'].items()])
    print(f"Antenna flags: {ant_flags}")
    
    # Print per-scan flags on one line
    scan_flags = ', '.join([f"{scan}: {100.0*info.get('flagged', 0)/info.get('total', 0):.1f}%" 
                           for scan, info in sorted(s['scan'].items(), key=lambda x: int(x[0]))])
    print(f"Scan flags: {scan_flags}")
    
    # Print a table of per-channel flags (10 channels per line)
    # s['spw:channel'] keys are flat strings like '0:0', '0:1', etc.
    spw_chans = defaultdict(dict)
    for key, info in s['spw:channel'].items():
        spw, chan = key.split(':')
        spw_chans[spw][chan] = info
    print("Channel flags:")
    block = 10
    for spw in sorted(spw_chans.keys(), key=int):
        chan_info = spw_chans[spw]
        chans = sorted(chan_info.keys(), key=int)
        pcts = [100.0 * chan_info[c].get('flagged', 0) / chan_info[c].get('total', 0)
                if chan_info[c].get('total', 0) > 0 else 0.0
                for c in chans]
        RED, RESET = "\033[31m", "\033[0m"
        for start in range(0, len(chans), block):
            chunk_chans = chans[start:start+block]
            chunk_pcts  = pcts[start:start+block]
            header = f"{'SPW':<5} " + "".join(f"{c:>7}" for c in chunk_chans)
            values = f"{spw:<5} " + "".join(
                f"{RED}{p:>6.1f}%{RESET}" if p >= 100.0 else f"{p:>6.1f}%"
                for p in chunk_pcts)
            if start == 0:
                print(header)
            print(values)

    # Print total flags percentage
    total_flagged = s.get('flagged', 0)
    total_points = s.get('total', 0)
    total_pct = 100.0 * total_flagged / total_points if total_points > 0 else 0
    print(f"Total flags: {total_flagged}/{total_points} ({total_pct:.2f}%)")


def ionosphere_rm(ms_file, h5parm_name, iono_dir=None, timestep_s=60.):
    """
    Ionospheric RM per antenna towards the phase centre of a single-field MS, every timestep_s seconds,
    written to an h5parm (sol000/rotationmeasure000) for DP3 applycal.
    """
    # local import: spinifex is only needed with iono_rm, a broken install must not stop the pipeline
    import inspect
    import astropy.units as u
    from spinifex import h5parm_tools
    from spinifex.vis_tools import ms_tools

    ms_path = Path(ms_file)
    meta = ms_tools.get_metadata_from_ms(ms_path)
    kwargs = {}
    if iono_dir:
        os.makedirs(iono_dir, exist_ok=True)
        kwargs['output_directory'] = Path(iono_dir)
    if 'timestep' in inspect.signature(ms_tools.get_rm_from_ms).parameters:  # not in old spinifex versions
        kwargs['timestep'] = timestep_s * u.s
    rms = ms_tools.get_rm_from_ms(ms_path, use_stations=list(meta.station_names), **kwargs)
    if os.path.exists(h5parm_name):
        os.remove(h5parm_name)
    h5parm_tools.write_rm_to_h5parm(rms=rms, h5parm_name=h5parm_name)
    allrm = np.concatenate([np.ravel(r.rm) for r in rms.values()])
    log.info(f"ionosphere_rm: {ms_file}: RM from {np.nanmin(allrm):.2f} to {np.nanmax(allrm):.2f} rad/m2 "
             f"(mean {np.nanmean(allrm):.2f}), written to {h5parm_name}")
    return h5parm_name

def ionosphere_rm_scans(ms_file, field, iono_dir=None):
    """Mean ionospheric RM per scan of `field`. Returns {scan: rm}."""
    # local import: spinifex is only needed with iono_rm, a broken install must not stop the pipeline
    from spinifex.get_rm import get_rm_from_skycoord

    loc = EarthLocation(lat=-30.7130*u.deg, lon=21.4430*u.deg, height=1086.6*u.m)  # MeerKAT
    if iono_dir:
        os.makedirs(iono_dir, exist_ok=True)
    kwargs = {'output_directory': Path(iono_dir)} if iono_dir else {}
    msmd = msmetadata()
    msmd.open(ms_file)
    try:
        fid = msmd.fieldsforname(field)[0]
        pc = msmd.phasecenter(fid)
        source = SkyCoord(pc['m0']['value']*u.rad, pc['m1']['value']*u.rad)
        out = {}
        for scan in msmd.scansforfield(fid):
            t = msmd.timesforscan(scan)
            times = Time(np.linspace(t.min(), t.max(), 5)/86400., format='mjd', scale='utc')
            rm = get_rm_from_skycoord(loc=loc, times=times, source=source, **kwargs)
            out[int(scan)] = float(np.nanmean(rm.rm))
            log.info(f"ionosphere_rm_scans: {field} scan {scan}: RM = {out[int(scan)]:.3f} rad/m2")
    finally:
        msmd.close()
    return out

def add_faraday_to_polangle(polangle, reffreq_hz, rm_iono, freqs_hz, order=3):
    """polangle coefficients (rad, in (nu-nu0)/nu0) with RM_iono*lambda^2 added."""
    base = np.atleast_1d(polangle).astype(float)
    nu = np.linspace(freqs_hz.min(), freqs_hz.max(), 200)
    x = (nu - reffreq_hz) / reffreq_hz
    total = np.polyval(base[::-1], x) + rm_iono * (299792458.0 / nu)**2
    return [float(c) for c in np.polyfit(x, total, max(order, len(base) - 1))[::-1]]


C_LIGHT = 299792458.0  # m/s



def polcal_model(band):
    """
    Model of 3C286 (J1331+3030) for casa.setjy(standard='manual') in the given MeerKAT band.
    Returns a dict with I [Jy], alpha, reffreq [str], polfrac, polangle [rad], rm [rad/m2].
    """
    if band == 'UHF':
        return dict(I=19.27475, alpha=[-0.42727, -0.14583], reffreq='0.816GHz',
                    polfrac=0.06398396324, polangle=0.41598756411, rm=0.12)
    if band in ('S', 'S0', 'S1', 'S2', 'S3', 'S4'):
        # Stokes I: Perley & Butler 2017, re-expanded about 2.8 GHz
        # polfrac and polangle: fits to Hugo & Perley 2024 between 1.75 and 3.5 GHz
        return dict(I=10.3230, alpha=[-0.5901, -0.1319, 0.0357], reffreq='2.8GHz',
                    polfrac=[0.10854, 0.01460, -0.01058], polangle=[0.553045, 0.037956, -0.078486], rm=0.0)
    return dict(I=14.7172, alpha=[-0.4507, -0.1798, 0.0357], reffreq='1.47GHz',
                polfrac=0.098, polangle=0.575959, rm=0.0)

def _freq_to_hz(freq):
    """'2.8GHz' / '816MHz' / '1.4e9Hz' (or a number in Hz) -> float in Hz."""
    if not isinstance(freq, str):
        return float(freq)
    s = freq.strip()
    for unit, scale in (('GHz', 1e9), ('MHz', 1e6), ('kHz', 1e3), ('Hz', 1.0)):
        if s.endswith(unit):
            return float(s[:-len(unit)]) * scale
    return float(s)

def polcal_model_eval(model, freqs_hz):
    """
    Evaluate a polcal_model() dict at freqs_hz, following the casa.setjy(standard='manual') conventions:
    spix in log10(nu/nu0), polindex and polangle as polynomials in (nu-nu0)/nu0.
    The rotmeas term is taken relative to the reference frequency (assumption, only matters if rm != 0).
    Returns Stokes I [Jy], fractional polarisation, polarisation angle [deg] (no ionosphere).
    """
    nu = np.asarray(freqs_hz, dtype=float)
    nu0 = _freq_to_hz(model['reffreq'])
    lr = np.log10(nu / nu0)
    I = model['I'] * (nu / nu0)**sum(a * lr**k for k, a in enumerate(np.atleast_1d(model['alpha'])))
    x = (nu - nu0) / nu0
    p = np.polyval(np.atleast_1d(model['polfrac'])[::-1], x)
    chi = np.polyval(np.atleast_1d(model['polangle'])[::-1], x) \
          + model['rm'] * ((C_LIGHT / nu)**2 - (C_LIGHT / nu0)**2)
    return I, p, np.degrees(chi)

def check_polcal_image(img_root, polcal, rm_iono=None, plotfile=None, txtfile=None):
    """
    Compare per-channel WSClean IQUV images of the polarisation calibrator with its model and log warnings.
    The source is integrated in a box of about +-2 beams around the Stokes I peak
    (Stokes I is compared as the peak in Jy/beam, i.e. assuming an unresolved source).

    img_root : WSClean -name prefix (channel images are <img_root>-NNNN-<Stokes>-image.fits)
    polcal   : field name of the polarisation calibrator (3C286 or 3C138, model from lib_polcal)
    rm_iono  : ionospheric RM [rad/m2] added to the model angle (None: no ionosphere)
    Returns the number of channels outside any limit, or None if no usable images were found.
    Only warns, never stops the pipeline (the caller should still catch exceptions).
    """

    # warning limits for check_polcal_image
    lim = {'angle_deg': 3.0,  # |measured - model| polarisation angle [deg]
                           'polfrac_rel': 0.05,  # |measured/model - 1| fractional polarisation
                           'v_over_i': 0.001,  # |V/I|
                           'stokesI_rel': 0.05}  # |measured/model - 1| Stokes I

    def load(fname):
        with fits.open(fname) as h:
            hdr = h[0].header
            data = np.asarray(h[0].data, dtype=float).squeeze()
        fax = next(i for i in range(1, hdr['NAXIS'] + 1) if str(hdr.get(f'CTYPE{i}', '')).startswith('FREQ'))
        return data, hdr, float(hdr[f'CRVAL{fax}'])

    ifiles = sorted(glob.glob(f"{img_root}-[0-9][0-9][0-9][0-9]-I-image.fits"))
    if not ifiles:
        log.warning(f"Polcal check: no channel images found for {img_root}, check skipped.")
        return None

    rows = []
    for ifile in ifiles:
        I, hdr, freq = load(ifile)
        if not np.isfinite(I).any() or np.nanmax(I) <= 0:
            continue  # fully flagged channel
        Q, U, V = (load(ifile[:-len('-I-image.fits')] + f'-{s}-image.fits')[0] for s in 'QUV')
        pix = abs(float(hdr['CDELT2']))
        half = max(3, int(round(2 * float(hdr.get('BMAJ', 5 * pix)) / pix)))
        y, x = np.unravel_index(np.nanargmax(I), I.shape)
        sl = (slice(max(y - half, 0), y + half + 1), slice(max(x - half, 0), x + half + 1))
        i, q, u, v = (np.nansum(a[sl]) for a in (I, Q, U, V))
        rows.append((freq, I[y, x], np.hypot(q, u) / i, 0.5 * np.degrees(np.arctan2(u, q)), v / i))
    if not rows:
        log.warning(f"Polcal check: all channel images of {img_root} are empty, check skipped.")
        return None

    freq, ipk, pfr, ang, voi = (np.array(c) for c in zip(*rows))
    from mepi import lib_polcal
    src, nu = lib_polcal.ALIASES[polcal], freq / 1e9
    I_m, p_m, ang_m = lib_polcal.stokes_i(src, nu), lib_polcal.pfrac(src, nu), lib_polcal.evpa_deg(src, nu, iono_rm=rm_iono or 0.0)
    wrap = lambda a: (a + 90.) % 180. - 90.  # polarisation angles are defined modulo 180 deg
    d_ang, d_p, d_I = wrap(ang - ang_m), pfr / p_m - 1., ipk / I_m - 1.
    bad = {'angle': np.abs(d_ang) > lim['angle_deg'],
           'polfrac': np.abs(d_p) > lim['polfrac_rel'],
           'V/I': np.abs(voi) > lim['v_over_i'],
           'Stokes I': np.abs(d_I) > lim['stokesI_rel']}
    nbad = int(np.sum(np.any(list(bad.values()), axis=0)))

    # table
    iono_txt = 'none' if rm_iono is None else f'{rm_iono:.2f} rad/m2'
    lines = [f"Polcal check of {img_root} (ionospheric RM added to model: {iono_txt})",
             f"Limits: angle {lim['angle_deg']} deg, polfrac {100*lim['polfrac_rel']:.0f}% rel, "
             f"V/I {100*lim['v_over_i']:.2f}%, Stokes I {100*lim['stokesI_rel']:.0f}% rel",
             f"{'freq_GHz':>8} {'I_Jy/b':>8} {'I_mod':>7} {'dI%':>6} {'p%':>6} {'p_mod%':>6} {'dp%':>6} "
             f"{'ang':>6} {'ang_mod' if rm_iono is None else 'mod+ion':>7} {'dang':>6} {'V/I%':>7}"]
    for k in range(len(freq)):
        flag = ''.join(m for key, m in zip(bad, 'apvI') if bad[key][k])
        lines.append(f"{freq[k]/1e9:8.3f} {ipk[k]:8.3f} {I_m[k]:7.3f} {100*d_I[k]:6.1f} {100*pfr[k]:6.2f} "
                     f"{100*p_m[k]:6.2f} {100*d_p[k]:6.1f} {ang[k]:6.2f} {ang_m[k]:7.2f} {d_ang[k]:6.2f} "
                     f"{100*voi[k]:7.3f} {flag}")
    if len(freq) > 2:
        lam2 = (C_LIGHT / freq)**2
        rm_fit = np.polyfit(lam2, np.radians(ang), 1)[0]
        rm_mod = np.polyfit(lam2, np.radians(ang_m), 1)[0]
        lines.append(f"Angle slope across the band: {rm_fit:.2f} rad/m2 measured, {rm_mod:.2f} rad/m2 model")
    for line in lines:
        log.info(line)
    if txtfile:
        with open(txtfile, 'w') as fh:
            fh.write('\n'.join(lines) + '\n')

    # warnings
    n = len(freq)
    if nbad == 0:
        log.info(f"Polcal check passed: all {n} channels within the limits.")
    else:
        for key, dev, scale, unit, lim_val in (('angle', d_ang, 1, 'deg', lim['angle_deg']),
                                               ('polfrac', d_p, 100, '% rel', 100 * lim['polfrac_rel']),
                                               ('V/I', voi, 100, '%', 100 * lim['v_over_i']),
                                               ('Stokes I', d_I, 100, '% rel', 100 * lim['stokesI_rel'])):
            if bad[key].any():
                log.warning(f"Polcal check: {key} outside {lim_val:g} {unit} in {int(bad[key].sum())}/{n} channels "
                            f"(max deviation {scale*dev[np.argmax(np.abs(dev))]:.2f} {unit})")
        # hints for typical angle failures
        if bad['angle'].sum() > n / 2:
            hints = {'angle sense inverted (measured = -model): check the HV phase sign': -ang_m,
                     'angle rotated by 90 deg (measured = model + 90): check the X/Y feed order': ang_m + 90.,
                     'angle mirrored and rotated (measured = 90 - model): check the X/Y labelling': 90. - ang_m}
            for hint, alt in hints.items():
                if np.median(np.abs(wrap(ang - alt))) < lim['angle_deg']:
                    log.warning(f"Polcal check: {hint}")
        d_mean = 0.5 * np.degrees(np.angle(np.mean(np.exp(2j * np.radians(d_ang)))))  # circular mean (mod 180)
        if np.std(wrap(d_ang - d_mean)) > lim['angle_deg']:
            log.warning("Polcal check: angle scatters strongly between channels, check the X-Y phase solutions")

    # plot
    if plotfile:
        try:
            # local import: only needed for the plot, a missing matplotlib only skips it ('Agg' must be set before pyplot)
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt
            f = freq / 1e9
            fig, axs = plt.subplots(4, 1, figsize=(7, 10), sharex=True)
            for ax, meas, mod, rel, ylabel in ((axs[0], ipk, I_m, lim['stokesI_rel'], 'Stokes I [Jy]'),
                                               (axs[1], 100 * pfr, 100 * p_m, lim['polfrac_rel'], 'Polarised fraction [%]')):
                ax.fill_between(f, mod * (1 - rel), mod * (1 + rel), color='0.85', label=f'model $\\pm${100*rel:.0f}%')
                ax.plot(f, mod, 'k-', label='model')
                ax.plot(f, meas, 'o', color='C0', label='measured')
                ax.set_ylabel(ylabel)
                ax.legend(fontsize=8)
            ang_label = 'model' if rm_iono is None else \
                f'model + iono. Faraday rot. (RM$_{{iono}}$ = {rm_iono:.2f} rad/m$^2$)'
            axs[2].fill_between(f, ang_m - lim['angle_deg'], ang_m + lim['angle_deg'], color='0.85',
                                label=f"$\\pm${lim['angle_deg']:g} deg around the model")
            axs[2].plot(f, ang_m, 'k-', label=ang_label)
            axs[2].plot(f, ang_m + wrap(ang - ang_m), 'o', color='C0', label='measured')
            axs[2].set_ylabel('Polarisation angle [deg]')
            axs[2].legend(fontsize=8)
            axs[3].axhspan(-100 * lim['v_over_i'], 100 * lim['v_over_i'], color='0.85')
            axs[3].axhline(0, color='k', lw=0.8)
            axs[3].plot(f, 100 * voi, 'o', color='C0')
            axs[3].set_ylabel('V/I [%]')
            axs[3].set_xlabel('Frequency [GHz]')
            axs[0].set_title(f'Polcal check: {nbad}/{n} channels outside limits')
            fig.tight_layout()
            fig.savefig(plotfile, dpi=100)
            plt.close(fig)
        except Exception as e:
            log.warning(f"Polcal check: plot not made ({e})")
    return nbad
