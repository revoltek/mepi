import os, glob
import casatasks as casa
from mepi import lib_mepi, lib_ms, lib_log, lib_runcode, lib_cfg, lib_walker, lib_sol

log = lib_log.log
cfg = lib_cfg.cfg
w = lib_walker.Walker("facetselfcal")

def run():

    ms_full_file = cfg['ms_full']

    for ms_tgt_file in glob.glob(os.path.join(cfg['path_ms'], os.path.basename(ms_full_file.rstrip('/').rstrip('\\')).replace('.MS', '_tgt_*.MS').replace('.ms', '_tgt_*.ms'))):
        ms_tgt = lib_ms.MS(ms_tgt_file)
        target = ms_tgt.find_targets()[0] # todo: handle multiple targets
        tname = target.replace('/', '_')  # target name for file paths (field names can contain '/')
        w = lib_walker.Walker(f"facetselfcal-{target}")
        log.info(f"Found existing target MS: {ms_tgt_file} ({target})")

        with w.if_todo("parang"):
            # selfcal only on scalar amp and possibly diag phase.
            # If diag phase needed, only for stokes I and consider parang is amp rot matrix and doesn't commute
            casa.flagmanager(vis=ms_tgt_file, mode='save', versionname='PreSelfcal')
            casa.applycal(vis=ms_tgt_file, flagbackup=False, parang=True)

        # copy the data in a new dir
        facetselfcal_dir = os.path.abspath(f'{tname}_facetselfcal')
        ms_fsc_file = os.path.join(facetselfcal_dir, os.path.basename(ms_tgt_file.rstrip('/\\')))

        with w.if_todo("copy-ms"):
            os.makedirs(facetselfcal_dir, exist_ok=True)
            log.info(f"Splitting corrected data: {ms_tgt_file} -> {ms_fsc_file}")
            casa.split(vis=ms_tgt_file, outputvis=ms_fsc_file, datacolumn='corrected')

        with w.if_todo("facetselfcal"):
            # facetselfcal's own MeerKAT defaults (--auto); image names are taken from the target
            parms = f'-i {tname} --auto'
            # direction-dependent calibration (facets), e.g. for fields with several bright sources
            if lib_cfg.target_value('facetselfcal_dde', tname, False):
                parms += ' --DDE'
                if cfg.get('facetselfcal_imsize') is None:  # --auto sets the image size only without --DDE
                    parms += ' --imsize=12000'
            # settings that can be changed in the config: --auto keeps a value given on the command line
            for key in ('imsize', 'channelsout', 'fitspectralpol', 'niter', 'stop', 'parallelgridding', 'avgfreqstep'):
                if cfg.get(f'facetselfcal_{key}') is not None:
                    parms += f' --{key}={cfg[f"facetselfcal_{key}"]}'
            # --auto always sets these itself for MeerKAT, so a config value would be silently ignored
            for key in ('solint_list', 'soltype_list', 'soltypecycles_list', 'smoothnessconstraint_list',
                        'msinnchan', 'msinstartchan'):
                if cfg.get(f'facetselfcal_{key}') is not None:
                    log.warning(f"facetselfcal_{key} is ignored: facetselfcal --auto sets it for MeerKAT")
            if cfg.get('facetselfcal_extra'):  # any further facetselfcal options, e.g. '--uvmin=1500'
                parms += f" {cfg['facetselfcal_extra']}"
            parms += f' {ms_fsc_file}'

            lib_runcode.run_facetselfcal.run(parms, logname=f"facetselfcal-{tname}", cwd=facetselfcal_dir)
