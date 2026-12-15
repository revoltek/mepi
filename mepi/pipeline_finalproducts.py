"""
Final data products from the facetselfcal-calibrated target MS.

For each target (run after the 'facetselfcal' step):
  * direction-independent facetselfcal run: apply the solutions of the last cycle (merged h5parm per MS)
    to CORRECTED_DATA; DDE run (facetselfcal_dde): image DATA with the facets and solutions of the last cycle
  * facetselfcal may split the data into several MSs (e.g. --auto: time chunks <ms>_chunk_NNN.ms.avg, one
    merged h5parm each); all MSs of the last cycle are calibrated and imaged together
  * 'full'    : Stokes I + Q/U at robust 0, followed by the RM synthesis chain
  * 'taper20' : the same with a 20" Gaussian taper
  * 'hires'   : Stokes I at robust -1

RM synthesis chain per product (run in the product folder):
  wsclean2rmtool.py -> rmsynth3d -> noise in polarized intensity -> rmclean3d
  -> rmtools_peakfitcube -> clipmap.py (blank where snrPIfit < 5) -> fractpol.py
"""

import os, re, glob
import numpy as np
from mepi import lib_ms, lib_log, lib_runcode, lib_cfg, lib_walker

log = lib_log.log
cfg = lib_cfg.cfg

# imaging set-ups; size and pixel scale can be changed with finalproducts_<name>_size / _scale
PRODUCTS = {
    'full':    dict(weight=0.0,  taper=None,     size=4096, scale='0.7arcsec', pol=True),
    'taper10': dict(weight=0.0,  taper='10asec', size=1844, scale='2.4arcsec', pol=True),
    'taper20': dict(weight=0.0,  taper='20asec', size=768,  scale='4arcsec',   pol=True),
    'hires':   dict(weight=-1.0, taper=None,     size=6000, scale='0.5arcsec', pol=False),
}
RM_PHI_MAX = 3000   # rad/m2, Faraday-depth range of rmsynth3d (-l)
RM_SAMPLES = 10     # samples per RMSF FWHM (-s)
CLIP_SIGMA = 6      # rmclean3d cutoff, in units of the PI noise
SNR_BLANK = 5       # blank the peak-fit maps where snrPIfit < this (RM-Tools corrects the PI bias from S/N 5)


def last_merged_h5(facetselfcal_dir):
    """
    Return (cycle, [(h5parm, MS), ...]) of the last facetselfcal cycle, sorted by MS name:
    h5_solutions/merged_selfcalcycleNNN_<ms>.h5, one per MS that facetselfcal calibrated
    (several with time chunks, e.g. --auto: <ms>_chunk_NNN.ms.avg).
    """
    pattern = re.compile(r'^merged_selfcalcycle(\d+)_(?!linearfulljones_)(.+)\.h5$')
    found = {}
    for h5 in glob.glob(os.path.join(facetselfcal_dir, 'h5_solutions', 'merged_selfcalcycle*.h5')):
        m = pattern.match(os.path.basename(h5))
        if m:
            found.setdefault(int(m.group(1)), []).append((h5, os.path.join(facetselfcal_dir, m.group(2))))
    if not found:
        raise RuntimeError(f"No merged facetselfcal solutions in {facetselfcal_dir}/h5_solutions")
    cycle = max(found)
    pairs = sorted(found[cycle], key=lambda hm: hm[1])
    missing = [ms for h5, ms in pairs if not os.path.isdir(ms)]
    if missing:
        raise RuntimeError(f"MS of the cycle {cycle} solutions not found: {missing}")
    # all MSs that facetselfcal imaged must have solutions of this cycle (an incomplete cycle is not used)
    for c in found:
        if len(found[c]) > len(pairs):
            raise RuntimeError(f"Cycle {cycle} has solutions for {len(pairs)} MSs, cycle {c} for {len(found[c])}: "
                               "last facetselfcal cycle incomplete?")
    return cycle, pairs


def facet_regions(facetselfcal_dir, cycle):
    """Facet layout of a DDE cycle: facet_regions/facets_NNN.reg (kept per cycle), else facets.reg."""
    for reg in (f'facets_{cycle:03d}.reg', 'facets.reg'):
        path = os.path.join(facetselfcal_dir, 'facet_regions', reg)
        if os.path.isfile(path):
            return path
    raise RuntimeError(f"facetselfcal_dde is set, but there are no facet regions in {facetselfcal_dir}/facet_regions "
                       "(was facetselfcal run with --DDE?)")


def h5_soltabs(h5):
    """Soltab names of sol000 with their number of polarizations."""
    import tables
    soltabs = {}
    with tables.open_file(h5) as H:
        for name, st in H.root.sol000._v_groups.items():
            axes = st.val.attrs['AXES']
            axes = (axes.decode() if isinstance(axes, bytes) else str(axes)).split(',')
            soltabs[name] = len(st.pol[:]) if 'pol' in axes else 1
    return soltabs


def h5_visibilities(h5):
    """
    WSClean option for Stokes I with these facet solutions, as facetselfcal chooses it:
    '-scalar-visibilities' (no polarization axis, or equal XX/YY), '-diagonal-visibilities' (different
    XX/YY) or '' (full-Jones, all correlations needed).
    """
    import tables
    option = '-scalar-visibilities'
    with tables.open_file(h5) as H:
        for name in ('amplitude000', 'phase000'):
            if name not in H.root.sol000._v_groups:
                continue
            st = H.root.sol000._v_groups[name]
            axes = st.val.attrs['AXES']
            axes = (axes.decode() if isinstance(axes, bytes) else str(axes)).split(',')
            if 'pol' not in axes:
                continue
            val = np.moveaxis(st.val[:], axes.index('pol'), 0)
            if val.shape[0] == 4:
                return ''
            if not np.allclose(val, val[:1], equal_nan=True):
                option = '-diagonal-visibilities'
    return option


def h5s_visibilities(h5s):
    """WSClean Stokes I option valid for all h5parms: the most general of h5_visibilities over them."""
    options = {h5_visibilities(h5) for h5 in h5s}
    for option in ('', '-diagonal-visibilities', '-scalar-visibilities'):
        if option in options:
            return option


def applycal_parms(h5):
    """DP3 applycal step for the amplitude000/phase000 soltabs of a facetselfcal merged h5parm."""
    soltabs = h5_soltabs(h5)
    ignored = [st for st in soltabs if st not in ('amplitude000', 'phase000')]
    if ignored:
        log.warning(f"{os.path.basename(h5)}: soltabs {ignored} are not applied")
    parms = f'steps=[ac] ac.type=applycal ac.parmdb={h5}'
    if soltabs.get('amplitude000') == 4 and soltabs.get('phase000') == 4:
        return parms + ' ac.correction=fulljones ac.soltab=[amplitude000,phase000]'
    steps = [st for st in ('amplitude000', 'phase000') if st in soltabs]
    if not steps:
        raise RuntimeError(f"{h5} has neither amplitude000 nor phase000")
    names = [st.replace('000', '') for st in steps]
    parms += f" ac.steps=[{','.join(names)}]"
    for name, st in zip(names, steps):
        parms += f' ac.{name}.correction={st}'
    return parms


def wsclean_common(p, datacolumn):
    """WSClean options shared by all images of one product (no -name, -pol, facets)."""
    parms = (f'-no-update-model-required -minuv-l 10.0 -size {p["size"]} {p["size"]} -scale {p["scale"]} '
             f'-reorder -parallel-reordering 4 -parallel-gridding 2 ')
    if p['size'] > 4096:
        parms += '-parallel-deconvolution 2048 '
    parms += f'-weight briggs {p["weight"]} '
    if p['taper']:
        parms += f'-taper-gaussian {p["taper"]} '
    parms += (f'-data-column {datacolumn} '
              '-multiscale -multiscale-scale-bias 0.75 -multiscale-max-scales 10 '
              '-mgain 0.75 -nmiter 12 -gridder wgridder -wgridder-accuracy 0.0001 -no-min-grid-resolution')
    return parms


def write_box_region(qu_image, size_arcsec, regfile):
    """DS9 box of size_arcsec centred on the image phase centre (CRVAL1/2)."""
    from astropy.io import fits
    h = fits.getheader(qu_image)
    with open(regfile, 'w') as f:
        f.write(f'# Region file format: DS9\nfk5\nbox({h["CRVAL1"]},{h["CRVAL2"]},{size_arcsec}",{size_arcsec}",0)\n')


def pi_noise(fdf_cube, regfile=None):
    """
    Noise in polarized intensity from the dirty FDF cube: robust std (MAD) at the outer quarters of
    the Faraday-depth axis, inside regfile (emission-free region) or, without one, over all pixels.
    """
    from astropy.io import fits
    from astropy.stats import mad_std
    from astropy.wcs import WCS
    with fits.open(fdf_cube) as hdul:
        data = np.squeeze(hdul[0].data)          # (phi, y, x)
        header = hdul[0].header
    nphi = data.shape[0]
    outer = np.r_[0:nphi // 4, nphi - nphi // 4:nphi]
    if regfile:
        import pyregion
        hdu2d = fits.PrimaryHDU(data=np.zeros(data.shape[-2:]), header=WCS(header).celestial.to_header())
        mask = pyregion.open(regfile).get_mask(hdu=hdu2d)
        if not mask.any():
            raise RuntimeError(f"Noise region {regfile} contains no pixels of {fdf_cube}")
        values = data[outer][:, mask]
    else:
        values = data[outer]
    return float(mad_std(values, ignore_nan=True))


def run():

    ms_full_file = cfg['ms_full']
    products = cfg.get('finalproducts_list', list(PRODUCTS))
    box_size = cfg.get('finalproducts_box_size', 720)  # arcsec, crop box for the RM synthesis

    for ms_tgt_file in glob.glob(os.path.join(cfg['path_ms'], os.path.basename(ms_full_file.rstrip('/').rstrip('\\')).replace('.MS', '_tgt_*.MS').replace('.ms', '_tgt_*.ms'))):
        ms_tgt = lib_ms.MS(ms_tgt_file)
        target = ms_tgt.find_targets()[0]  # todo: handle multiple targets
        tname = target.replace('/', '_')
        w = lib_walker.Walker(f"finalproducts-{target}")

        facetselfcal_dir = os.path.abspath(f'{tname}_facetselfcal')
        cycle, pairs = last_merged_h5(facetselfcal_dir)
        h5s = [h5 for h5, ms in pairs]
        mss = ' '.join(ms for h5, ms in pairs)   # all MSs of the last cycle, imaged together
        dde = lib_cfg.target_value('facetselfcal_dde', tname, False)
        log.info(f"{target}: final products from {len(pairs)} MS(s) with the cycle {cycle} solutions: "
                 + ', '.join(f'{os.path.basename(ms)} <- {os.path.basename(h5)}' for h5, ms in pairs))

        if dde:
            # DATA with the facet solutions applied by WSClean (one h5parm per MS, in the order of the MSs)
            datacolumn = 'DATA'
            reg = facet_regions(facetselfcal_dir, cycle)
            soltabs = [st for st in ('amplitude000', 'phase000') if st in h5_soltabs(h5s[0])]
            facets = f"-facet-regions {reg} -apply-facet-solutions {','.join(h5s)} {','.join(soltabs)}"
            # Stokes I images: scalar, diagonal or all correlations, depending on the solutions
            vis_i = h5s_visibilities(h5s)
            log.info(f"{target}: DDE imaging with facets {os.path.basename(reg)}")
        else:
            datacolumn = 'CORRECTED_DATA'
            facets = ''
            vis_i = ''  # -scalar/-diagonal-visibilities need -apply-facet-solutions (WSClean 3.8)
            with w.if_todo("applycal"):
                for h5, ms in pairs:
                    lib_runcode.run_dp3.run(f'msin={ms} msin.datacolumn=DATA msout=. msout.datacolumn=CORRECTED_DATA '
                                            f'{applycal_parms(h5)}', logname=f"finalproducts-applycal-{tname}")

        for name in products:
            p = dict(PRODUCTS[name])
            p['size'] = cfg.get(f'finalproducts_{name}_size', p['size'])
            p['scale'] = cfg.get(f'finalproducts_{name}_scale', p['scale'])
            pdir = os.path.abspath(os.path.join(cfg['path_imgs'], f'{tname}_final', name))
            os.makedirs(pdir, exist_ok=True)
            logname = f"finalproducts-{tname}-{name}"
            common = f'{wsclean_common(p, datacolumn)} {facets}'

            if p['pol']:
                # deconvolution in Faraday-depth space (WSClean >= 3.8; with -multiscale: MSRM); no spectral
                # fitting or -squared-channel-joining with -rm-deconvolution
                with w.if_todo(f"{name}-image-QU"):
                    lib_runcode.run_wsclean.run(
                        f'{common} -pol QU -join-polarizations -join-channels -rm-deconvolution '
                        f'-channels-out 30 -deconvolution-threads 8  -auto-mask 4 -auto-threshold 2 -niter 100000 '
                        f'-name {pdir}/{tname}-QU {mss}', logname=logname, cwd=pdir)

                with w.if_todo(f"{name}-image-I"):
                    lib_runcode.run_wsclean.run(
                        f'{common} -pol i {vis_i} -join-channels -channels-out 30 '
                        f'-deconvolution-channels 8 -fit-spectral-pol {cfg.get("finalproducts_fitspectralpol", 7)} '
                        f'-auto-mask 3 -auto-threshold 1 -niter 45000 '
                        f'-name {pdir}/{tname}-I {mss}', logname=logname, cwd=pdir)

                # Q, U and I cubes: flag outlier channels, convolve to a common beam, crop to a box
                with w.if_todo(f"{name}-rm-cubes"):
                    regfile = lib_cfg.target_value('finalproducts_box_reg', tname)
                    if regfile:
                        regfile = os.path.abspath(regfile)
                    else:
                        regfile = os.path.join(pdir, 'box.reg')
                        write_box_region(os.path.join(pdir, f'{tname}-QU-0000-Q-image.fits'), box_size, regfile)
                    lib_runcode.run_wsclean2rmtool.run(
                        f'{tname}-QU -i {tname}-I -f freqs.dat -n noise.dat --flag 5 --flag-beam 5 -c --mask-reg {regfile}',
                        logname=logname, cwd=pdir)

                with w.if_todo(f"{name}-rm-synth"):
                    lib_runcode.run_rmsynth3d.run(
                        f'-v -l {RM_PHI_MAX} -s {RM_SAMPLES} -n noise.dat -w variance -o rmtoolsynth '
                        f'StokesQ.fits StokesU.fits freqs.dat', logname=logname, cwd=pdir)

                # noise in polarized intensity, kept in a file for the later steps
                noisefile = os.path.join(pdir, 'pi_noise.txt')
                with w.if_todo(f"{name}-rm-noise"):
                    noisereg = lib_cfg.target_value('finalproducts_noise_reg', tname)
                    sigma = pi_noise(os.path.join(pdir, 'rmtoolsynthFDF_tot_dirty.fits'),
                                     os.path.abspath(noisereg) if noisereg else None)
                    with open(noisefile, 'w') as f:
                        f.write(f'{sigma:.9e}\n')
                    log.info(f"{target} {name}: polarized-intensity noise {sigma:.3e} Jy/beam "
                             f"({'region ' + noisereg if noisereg else 'all pixels of the crop box'})")
                sigma = float(open(noisefile).read())

                with w.if_todo(f"{name}-rm-clean"):
                    lib_runcode.run_rmclean3d.run(
                        f'-v --ncores 64 --chunk 10000 -o rmtoolclean -c {CLIP_SIGMA * sigma:.9e} '
                        f'rmtoolsynthFDF_tot_dirty.fits rmtoolsynthRMSF_tot.fits', logname=logname, cwd=pdir)

                # peak fit: RM, polarized intensity and de-rotated angle (the prefix needs a folder)
                pfc = f'pfc/{tname}_'
                with w.if_todo(f"{name}-rm-peakfit"):
                    lib_runcode.run_rmpeakfit.run(f'-v -p rmtoolsynthFDF_tot_dirty.fits freqs.dat {pfc}',
                                                  logname=logname, cwd=pdir)

                with w.if_todo(f"{name}-rm-blank-fractpol"):
                    lib_runcode.run_clipmap.run(
                        f'-n 1 -s {SNR_BLANK} -p {pfc}snrPIfit.fits '
                        f'{pfc}ampPeakPIfitEff.fits {pfc}phiPeakPIfit_rm2.fits {pfc}polAngle0Fit_deg.fits',
                        logname=logname, cwd=pdir)
                    lib_runcode.run_fractpol.run(
                        f'StokesI_MFS.fits {pfc}ampPeakPIfitEff-blanked.fits -o {pfc}fractpol.fits',
                        logname=logname, cwd=pdir)

            else:
                with w.if_todo(f"{name}-image-I"):
                    lib_runcode.run_wsclean.run(
                        f'{common} -pol i {vis_i} -join-channels -channels-out 8 -fit-spectral-pol 3 '
                        f'-auto-mask 3 -auto-threshold 1 -niter 100000 '
                        f'-name {pdir}/{tname}-I {mss}', logname=logname, cwd=pdir)