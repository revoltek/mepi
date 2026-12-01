import os, time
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


def xyamb(logger, xytab, xyout='', evpa_model_deg=None, outlier_deg=20):
    """
    Resolve the 180-degree ambiguity of the cross-hand (X-Y) phase solutions (Xf) of linear feeds.

    For each solution time and spw:
      1. continuity in frequency: the doubled phase 2*phi has no ambiguity; it is unwrapped along the
         valid channels and halved, giving a solution continuous in frequency up to one global 180-deg branch;
      2. global branch: chosen to agree with the raw solver output in the 'anchor' channels. The solver
         picks the right branch where the model Stokes U of the polcal has the same sign as the data, which
         is safe where the model EVPA is far from 0/90 deg. With evpa_model_deg (callable: freq [Hz] -> model
         EVPA [deg], including any ionospheric rotation) the anchors are weighted by |sin(2 chi_model)|;
         without it all valid channels have equal weight (majority).
    Channels more than outlier_deg off the vector mean of their +-3 valid neighbours (doubled phase, iteratively,
    worst first) are excluded (noisy solutions, e.g. RFI) and, at the end, replaced by the final phase
    interpolated from the good channels (not flagged, so that applycal does not flag those channels in the data).
    Channels whose final phase differs from the raw one by 180 deg are flipped (CPARAM *= -1).
    The previous version compared each phase with the band mean without wrapping at +-180 deg and wrongly
    flipped solutions that cross +-180 deg.
    """
    tb = table()
    if xyout == '':
        xyout = xytab
    if xyout != xytab:
        tb.open(xytab)
        tb.copy(xyout, deep=True)
        tb.clearlocks()
        tb.close()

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
        if evpa_model_deg is not None:
            w_anchor = np.abs(np.sin(2 * np.radians(np.asarray(evpa_model_deg(freqs), dtype=float))))
        else:
            w_anchor = np.ones(len(freqs))
        for t in np.unique(times[spws == spw]):
            rows = np.where((spws == spw) & (times == t))[0]
            for ipol in range(c.shape[0]):
                # one representative phase per channel (Xf is the same for all antennas): vector mean over rows
                z = np.where(fl[ipol][:, rows], 0, c[ipol][:, rows]).sum(axis=1)
                valid = np.abs(z) > 0
                if valid.sum() < 2:
                    continue
                ph_raw = np.angle(z)                                  # rad
                idx = np.where(valid)[0]
                # flag channels off the smooth trend (e.g. RFI). Done on the wrapped doubled phase (no unwrap, so that
                # adjacent outliers cannot cause a branch slip): each channel is compared with the vector mean of
                # its +-3 valid neighbours, and the worst one is removed until none deviates by more than outlier_deg.
                u = np.exp(2j * ph_raw[idx])
                keep = np.ones(len(idx), dtype=bool)
                while keep.sum() > 2:
                    k = np.where(keep)[0]
                    dev = np.array([np.abs(np.angle(u[k[j]] * np.conj(u[k[np.r_[max(0, j - 3):j, j + 1:min(len(k), j + 4)]]].sum())))
                                    for j in range(len(k))]) / 2
                    if dev.max() <= np.radians(outlier_deg):
                        break
                    keep[k[dev.argmax()]] = False
                bad = ~keep
                idx_bad = idx[bad]
                if bad.any():
                    logger.warning(f'xyamb: spw {spw} time {t:.0f} pol {ipol}: {int(bad.sum())} channels more than '
                                   f'{outlier_deg} deg off their neighbours, replaced by interpolation: '
                                   f'{np.round(freqs[idx_bad] / 1e6).tolist()} MHz')
                    idx = idx[~bad]
                dbl = np.unwrap(2 * ph_raw[idx])
                jumps = np.abs(np.diff(dbl)) / 2
                if np.any(jumps > np.radians(45)):
                    logger.warning(f'xyamb: spw {spw}: Xf changes by up to {np.degrees(jumps.max()):.0f} deg between adjacent '
                                   f'valid channels; continuity may be unreliable there')
                ph_cont = dbl / 2
                # 0 or pi offset of the raw solution from the continuous one, per channel
                d = np.angle(np.exp(1j * (ph_raw[idx] - ph_cont)))
                same = np.abs(d) < np.pi / 2
                w = w_anchor[idx]
                branch = 0.0 if w[same].sum() >= w[~same].sum() else np.pi
                if max(w[same].sum(), w[~same].sum()) / w.sum() < 0.8:
                    logger.warning(f'xyamb: spw {spw} time {t:.0f} pol {ipol}: global branch poorly constrained '
                                   f'(anchor agreement {max(w[same].sum(), w[~same].sum()) / w.sum():.2f}); check Xf')
                ph_final = ph_cont + branch
                flip = np.abs(np.angle(np.exp(1j * (ph_final - ph_raw[idx])))) > np.pi / 2
                for k in idx[flip]:
                    c[ipol, k, rows] *= -1.0
                nflip_tot += int(flip.sum())
                # outliers: Xf interpolated in frequency from the good channels (continuous phase, constant at the
                # band edges), left unflagged so that applycal does not flag the data there
                if len(idx_bad):
                    amp = np.abs(c[ipol][np.ix_(idx, rows)]).mean()
                    ph_bad = np.interp(freqs[idx_bad], freqs[idx], ph_final)
                    for k, p in zip(idx_bad, ph_bad):
                        c[ipol, k, rows] = amp * np.exp(1j * p)
                        fl[ipol, k, rows] = False
                logger.info(f'xyamb: spw {spw} time {t:.0f} pol {ipol}: flipped {int(flip.sum())}/{len(idx)} channels '
                            f'(anchor weight agreeing with the global branch: {max(w[same].sum(), w[~same].sum()) / w.sum():.2f})')
    tb.putcol('CPARAM', c)
    tb.putcol('FLAG', fl)
    tb.flush()
    tb.clearlocks()
    tb.close()
    logger.info(f'xyamb: flipped {nflip_tot} channel solutions in total')
