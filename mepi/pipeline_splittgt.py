import os, glob
import casatasks as casa
from mepi import lib_mepi, lib_ms, lib_log, lib_runcode, lib_cfg, lib_walker, lib_sol

log = lib_log.log
cfg = lib_cfg.cfg
w = lib_walker.Walker("splittgt")

def run():

    ms_full_file = cfg['ms_full']
    ms_tgt_file = os.path.join(cfg['path_ms'], os.path.basename(ms_full_file.rstrip('/').rstrip('\\')).replace('.MS', '_tgt.MS').replace('.ms', '_tgt.ms'))
    ms_full = lib_ms.MS(ms_full_file)
    # solution tables
    tab = lib_sol.tab

    # cfg 'exclude_targets': TARGET fields not to split/calibrate (e.g. observed by mistake)
    exclude = cfg.get('exclude_targets') or []
    target_list = [t for t in ms_full.find_targets() if t not in exclude]
    log.info(f'Targets: {target_list}' + (f' (excluded: {exclude})' if exclude else ''))
    if not target_list:
        raise ValueError('No targets left after exclude_targets')
    Targets = ','.join(target_list)

    #########################################################################
    # Split the target
    if not os.path.exists(ms_tgt_file):
        log.info('Splitting target...')
        spw_selection = ms_full.get_spw_noedges() # select all channels but the first and last 5%
        casa.split(vis = ms_full_file, outputvis = ms_tgt_file, field = f"{Targets}", datacolumn = 'data', spw = spw_selection)
        log.info(f'Target split and saved in {ms_tgt_file}')
    else:
        log.info('Target has already been split previously')
    lib_mepi.print_flags(ms_tgt_file)
    ms_tgt = lib_ms.MS(ms_tgt_file)
    ms_tgt.swap_feeds()

    if cfg['ref_ant'] is not None:
        ref_ant = cfg['ref_ant']
        log.info(f"Using user-specified reference antenna: {ref_ant}")
    else:
        ref_ant = ms_tgt.find_reference_antenna()
        log.info(f"Using automatically selected reference antenna: {ref_ant}")

    #############################################################################
    # First apply the calibration from crosscal to the target, flag, and split the target for self-calibration
    with w.if_todo("applycal"):
        log.info('Applying calibration to target...')
        # each target gets only the secondary solutions of its own phase calibrator (explicit gainfield)
        for target, pc in ms_full.target_phasecal_map().items():
            if target in target_list:
                casa.applycal(vis=ms_tgt_file, field=target, parang=False, flagbackup=False, interp=['linear,linearflag'] * 7,
                              gaintable=[tab['B'], tab['Df'], tab['Xf_ambcorr'], tab['Ga'], tab['Ksec'], tab['Gpsec'], tab['Tsec']],
                              gainfield=['', '', '', '', pc, pc, pc])
        lib_mepi.print_flags(ms_tgt_file)

    with w.if_todo("flag"):
        # Standard flagging for shadowing, zero-clip, and auto-correlation
        log.info('Flagging target...')
        casa.flagdata(vis=ms_tgt_file, flagbackup=False, mode='shadow')
        casa.flagdata(vis=ms_tgt_file, flagbackup=False, mode='manual', autocorr=True)
        casa.flagdata(vis=ms_tgt_file, flagbackup=False, mode='clip', clipzeros=True, clipminmax=[0.0, 1000.0]) # high for virgo A, 100 is ok for others
        if ms_tgt.band == "UHF" or ms_tgt.band == "L": 
            lib_runcode.run_mask_ms.run(f"--mask {lib_runcode.rfimask} --accumulation_mode or --memory 4096 --uvrange 0~1000 --statistics {ms_tgt_file}")
        lib_mepi.print_flags(ms_tgt_file)
        casa.flagmanager(vis=ms_tgt_file, mode='save', versionname='PreAoflagger')
        lib_runcode.run_aoflagger.run(f"-strategy {lib_runcode.aoflagger_strategy1} -column CORRECTED_DATA {ms_tgt_file}")
        lib_runcode.run_aoflagger.run(f"-strategy {lib_runcode.aoflagger_strategy1} -column CORRECTED_DATA {ms_tgt_file}") # twice
        lib_mepi.print_flags(ms_tgt_file)

    # Split the target averaged in freq and time
    log.info('Splitting target avg...')
    for target in ms_tgt.find_targets():
        log.info(f"Target {target}")
        tname = target.replace('/', '_')  # target name for file paths (field names can contain '/')
        ms_tgtavg_file = ms_tgt_file.replace('.MS', f"_{tname}.MS").replace('.ms', f"_{tname}.ms")
        if not os.path.exists(ms_tgtavg_file):
            casa.split(vis = ms_tgt_file, outputvis = ms_tgtavg_file, field = f"{target}", datacolumn = 'corrected',
                    width=cfg['freqbin'], timebin=cfg['timebin'])
            log.info(f'Target split and saved in {ms_tgtavg_file}')
            lib_mepi.print_flags(ms_tgtavg_file)
        else:
            log.info(f'Target {target} has already been split previously')

        # correct the averaged target data for the ionospheric Faraday rotation (spinifex RM, applied with DP3)
        if cfg.get('iono_rm_target', False):
            with w.if_todo(f"iono_rm-{target}"):
                with lib_ms.open_table(ms_tgtavg_file) as t:
                    state = t.getkeyword('MEPI_IONO_RM') if 'MEPI_IONO_RM' in t.keywordnames() else None
                if state == 'done':
                    log.info(f"Ionospheric RM already corrected in {ms_tgtavg_file}, skipping.")
                elif state == 'running':
                    raise RuntimeError(f"A previous ionospheric RM correction of {ms_tgtavg_file} did not finish, so its DATA "
                                       f"may be partly corrected: remove {ms_tgtavg_file} and rerun splittgt.")
                else:
                    h5_iono = os.path.join(cfg['path_sols'], f"{tname}_ionosphere_rm.h5")
                    lib_mepi.ionosphere_rm(ms_tgtavg_file, h5_iono, cfg.get('iono_dir'))
                    with lib_ms.open_table(ms_tgtavg_file) as t:
                        t.putkeyword('MEPI_IONO_RM', 'running')
                    lib_runcode.run_dp3.run(f'msin={ms_tgtavg_file} msin.datacolumn=DATA msout=. msout.datacolumn=DATA '
                                            f'steps=[cor] cor.type=correct cor.parmdb={h5_iono} '
                                            f'cor.correction=rotationmeasure000 cor.invert=True',
                                            logname=f"DP3-iono-{tname}")
                    with lib_ms.open_table(ms_tgtavg_file) as t:
                        t.putkeyword('MEPI_IONO_RM', 'done')
                    log.info(f"Ionospheric RM corrected in DATA of {ms_tgtavg_file}")
