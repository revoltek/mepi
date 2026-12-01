import os
from casatools import table
import numpy as np
from mepi import lib_log, lib_cfg

log = lib_log.log
cfg = lib_cfg.cfg

# Name your gain tables
tab = {'Ginit' : 'gain_init_bp.cal',
        'K' : 'delay_bp.cal',
        'B' : 'bandpass.cal',
        'Gp' : 'gain_p_bp.cal',
        'Ga' : 'gain_a_bp.cal',
        'Ksec' : 'delay_sec.cal',
        'Tsec' : 'T_sec.cal',
        'Gpsec' : 'gain_p_sec.cal',
        'Kpol' : 'delay_pol.cal',
        'Gppol' : 'gain_p_pol.cal',
        # Pol cal tables
        'Xf' : 'Xf.cal',
        'Xf_ambcorr' : 'Xf_ambcorr.cal',
        'Df' : 'Df.cal'}

# Fix some variables
for name in tab:
    tab[name] = os.path.join(cfg['path_sols'], tab[name])


def _outliers(ph, max_dev_deg, nnb=3):
    """Boolean mask of channels whose doubled phase deviates by more than max_dev_deg from the vector mean of
    their +-nnb neighbours. Worst first, iteratively; no unwrapping, so adjacent outliers cannot cause a slip."""
    u = np.exp(2j * ph)
    keep = np.ones(len(ph), dtype=bool)
    while keep.sum() > 2:
        k = np.where(keep)[0]
        dev = [np.abs(np.angle(u[k[j]] * np.conj(u[k[np.r_[max(0, j - nnb):j, j + 1:min(len(k), j + nnb + 1)]]].sum()))) / 2
               for j in range(len(k))]
        if max(dev) <= np.radians(max_dev_deg):
            break
        keep[k[np.argmax(dev)]] = False
    return ~keep


def xyamb(logger, xytab, xyout='', evpa_model_deg=None, outlier_deg=20):
    """
    Resolve the 180-deg ambiguity of the X-Y phase (Xf) of linear feeds, per spw, solution time and pol.
      - Outliers (e.g. RFI), more than outlier_deg off their neighbours, are excluded and at the end replaced by
        the interpolated phase, unflagged (so that applycal with 'linearflag' does not flag the data there).
      - Continuity: 2*phi has no ambiguity; unwrapped in frequency and halved, it fixes Xf up to one global branch.
      - Global branch: the one the solver found in most channels, weighted by |sin 2 chi_model| if
        evpa_model_deg (freq [Hz] -> polcal model EVPA [deg]) is given: the solver is reliable where the
        model Stokes U is far from zero.
    """
    tb = table()
    if xyout and xyout != xytab:
        tb.open(xytab)
        tb.copy(xyout, deep=True)
        tb.close()
    xyout = xyout or xytab

    tb.open(xyout + '/SPECTRAL_WINDOW')
    chan_freqs = [tb.getcell('CHAN_FREQ', i) for i in range(tb.nrows())]
    tb.close()

    tb.open(xyout, nomodify=False)
    c = tb.getcol('CPARAM')          # (npol, nchan, nrow)
    fl = tb.getcol('FLAG')
    spws = tb.getcol('SPECTRAL_WINDOW_ID')
    times = tb.getcol('TIME')
    nflip_tot = 0
    for spw in np.unique(spws):
        freqs = np.asarray(chan_freqs[spw])
        w_all = np.ones(len(freqs)) if evpa_model_deg is None else np.abs(np.sin(2 * np.radians(evpa_model_deg(freqs))))
        for t in np.unique(times[spws == spw]):
            rows = np.where((spws == spw) & (times == t))[0]
            for ipol in range(c.shape[0]):
                # Xf is the same for all antennas: one phase per channel, vector mean over rows
                z = np.where(fl[ipol][:, rows], 0, c[ipol][:, rows]).sum(axis=1)
                idx = np.where(np.abs(z) > 0)[0]
                if len(idx) < 2:
                    continue
                ph_raw = np.angle(z)
                bad = _outliers(ph_raw[idx], outlier_deg)
                idx_bad, idx = idx[bad], idx[~bad]
                if len(idx_bad):
                    logger.warning(f'xyamb: spw {spw} time {t:.0f} pol {ipol}: {len(idx_bad)} channels more than {outlier_deg} deg '
                                   f'off their neighbours, interpolated: {np.round(freqs[idx_bad] / 1e6).tolist()} MHz')
                ph_cont = np.unwrap(2 * ph_raw[idx]) / 2
                if np.any(np.abs(np.diff(ph_cont)) > np.radians(45)):
                    logger.warning(f'xyamb: spw {spw}: Xf jumps by more than 45 deg between adjacent channels')
                same = np.abs(np.angle(np.exp(1j * (ph_raw[idx] - ph_cont)))) < np.pi / 2   # raw on the continuous branch
                w = w_all[idx]
                agree = max(w[same].sum(), w[~same].sum()) / w.sum()
                ph_final = ph_cont + (0.0 if w[same].sum() >= w[~same].sum() else np.pi)
                flip = np.abs(np.angle(np.exp(1j * (ph_final - ph_raw[idx])))) > np.pi / 2
                c[ipol][np.ix_(idx[flip], rows)] *= -1.0
                nflip_tot += int(flip.sum())
                if len(idx_bad):
                    amp = np.abs(c[ipol][np.ix_(idx, rows)]).mean()
                    c[ipol][np.ix_(idx_bad, rows)] = amp * np.exp(1j * np.interp(freqs[idx_bad], freqs[idx], ph_final))[:, None]
                    fl[ipol][np.ix_(idx_bad, rows)] = False
                (logger.warning if agree < 0.8 else logger.info)(
                    f'xyamb: spw {spw} time {t:.0f} pol {ipol}: flipped {int(flip.sum())}/{len(idx)} channels '
                    f'(weighted agreement with the global branch: {agree:.2f})')
    tb.putcol('CPARAM', c)
    tb.putcol('FLAG', fl)
    tb.close()
    logger.info(f'xyamb: flipped {nflip_tot} channel solutions in total')
