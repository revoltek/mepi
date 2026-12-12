import os, sys, json
import casatasks as casa
from casatools import msmetadata
import numpy as np
from mepi import lib_mepi, lib_ms, lib_log, lib_runcode, lib_cfg, lib_walker, lib_sol

log = lib_log.log
cfg = lib_cfg.cfg
w = lib_walker.Walker("crosscal")

def run():
    """
    Run the cross-calibration part of the mepi pipeline on a given config file.
    """

    # set filenames
    ms_full_file = cfg['ms_full']
    ms_cal_file = os.path.join(cfg['path_ms'], os.path.basename(ms_full_file.rstrip('/').rstrip('\\')).replace('.MS', '_cal.MS').replace('.ms', '_cal.ms'))
    ms_full = lib_ms.MS(ms_full_file)
    # solution tables
    tab = lib_sol.tab

    PhaseCal = ','.join(ms_full.find_phase_calibrator())
    PolCal = ','.join(ms_full.find_pol_calibrator())
    BandPassCal = ','.join(ms_full.find_bandpass_calibrator())
    if PhaseCal is None or PolCal is None or BandPassCal is None:
        log.error("Could not find all calibrators in the MS.")
        sys.exit(1)

    # calibrator images in their own folders: <path_imgs>/<calibrator>_crosscal/
    img_dir_phasecal = os.path.join(cfg['path_imgs'], f"{PhaseCal.replace('/', '_')}_crosscal")
    img_dir_polcal = os.path.join(cfg['path_imgs'], f"{PolCal.replace('/', '_')}_crosscal")
    for d in (img_dir_phasecal, img_dir_polcal):
        os.makedirs(d, exist_ok=True)

    ###########################
    # Split the calibrators
    if not os.path.exists(ms_cal_file):
        log.info('Splitting calibrators...')
        spw_selection = ms_full.get_spw_noedges() # select all channels but the first and last 5%
        casa.split(vis = ms_full_file, outputvis = ms_cal_file, field = f"{BandPassCal},{PolCal},{PhaseCal}", 
                   datacolumn = 'data', spw = spw_selection)
        log.info(f'Calibrators split and saved in {ms_cal_file}')
        lib_mepi.print_flags(ms_cal_file)
    else:
        log.info('Calibrators have already been split previously')

    ms_cal = lib_ms.MS(ms_cal_file)
    ms_cal.swap_feeds()
    if cfg['ref_ant'] is not None:
        ref_ant = cfg['ref_ant']
        log.info(f"Using user-specified reference antenna: {ref_ant}")
    else:
        ref_ant = ms_cal.find_reference_antenna()
        log.info(f"Using automatically selected reference antenna: {ref_ant}")

    # field ids for imaging
    msmd = msmetadata()
    msmd.open(ms_cal_file)
    PhaseCal_id = msmd.fieldsforname(PhaseCal)[0]
    PolCal_id = msmd.fieldsforname(PolCal)[0]
    msmd.close()
    # imaging parameters scaled from S1 band
    pixelscale = round(0.7 * (2.4/(ms_cal.freq_center*1e-9)), 1) # arcsec
    log.debug(f"Using pixel scale of {pixelscale} arcsec for imaging")

    #######################################################################################################################################
    #######################################################################################################################################
    #######################################################################################################################################

    with w.if_todo("flag_init"):
        # Standard flagging for shadowing, zero-clip, and auto-correlation
        casa.flagdata(vis=ms_cal_file, flagbackup=False, mode='shadow')
        casa.flagdata(vis=ms_cal_file, flagbackup=False, mode='manual', autocorr=True)
        casa.flagdata(vis=ms_cal_file, flagbackup=False, mode='clip', clipzeros=True)#, clipminmax=[0.0, 100.0])

        # clip known bad regions
        if ms_cal.band == "UHF": 
            casa.flagdata(vis=ms_cal_file, flagbackup=False, mode='manual', spw='*:925~945MHz, *:950~960MHz') # UHF bad data
        elif ms_cal.band == "L": 
            casa.flagdata(vis=ms_cal_file, flagbackup=False, mode='manual', spw='*:856~880MHz, *:1658~1800MHz, *:1419.8~1421.3MHz') # suggested by SARAO for Lband
        elif ms_cal.band == "S1": 
            casa.flagdata(vis=ms_cal_file, flagbackup=False, mode='manual', spw='*:2150~2161MHz, *:2312~2324MHz, *:2198~2203MHz, *:2251.5~2253.5MHz, *:2361~2366MHz, *:2491.5~2492.5MHz') # resonances+RFI S1 band
        elif ms_cal.band == "S3":
            casa.flagdata(vis=ms_cal_file, flagbackup=False, mode='manual', spw='*:2405~2462MHz, *:2480.1~2501.2MHz, *:2623~2627MHz, *:3222~3282MHz')  # resonances+RFI S4 band
        elif ms_cal.band == "S4":
            casa.flagdata(vis=ms_cal_file, flagbackup=False, mode='manual', spw='*:2623~2627MHz, *:3222~3282MHz, *:3395~3410MHz')  # resonances+RFI S4 band


        else:
            log.warning(f"No specific flagging range defined for band {ms_cal.band}, only generic flags applied.")

        if ms_cal.band == "UHF" or ms_cal.band == "L": 
            lib_runcode.run_mask_ms.run(f"--mask {lib_runcode.rfimask} --accumulation_mode or --memory 4096 --uvrange 0~1000 --statistics {ms_cal_file}")
        lib_mepi.print_flags(ms_cal_file)

    with w.if_todo("set_flux_model"):
        # Set flux density scale
        for cal in set(BandPassCal.split(',')+PolCal.split(',')):
            log.info('Setting model for calibrator %s' % cal)
            if cal == 'J1939-6342':
                if ms_cal.band == "UHF":
                    log.info('-- setting UHF-band model for flux calibrator J1939-6342')
                    casa.clearcal(vis=ms_cal_file, addmodel=True)
                    lib_runcode.run_crystalball.run(f"{ms_cal_file} -sm {os.path.join(cfg['mepi_dir'], 'parsets/J1939-6342_UHF.txt')} -f {cal} -j 2")
                else:
                    casa.setjy(vis = ms_cal_file, field = cal, standard = 'Stevens-Reynolds 2016', usescratch = True)
            elif cal == 'J0408-6545':
                if ms_cal.band == "UHF":
                    log.info('-- setting UHF-band model for flux calibrator J0408-6545')
                    casa.clearcal(vis=ms_cal_file, addmodel=True)
                    lib_runcode.run_crystalball.run(f"{ms_cal_file} -sm {os.path.join(cfg['mepi_dir'], 'parsets/J0408-6545_UHF.txt')} -f {cal} -j 2")
                else:
                    a=-0.9790; b=3.3662; c=-1.1216; d=0.0861
                    reffreq,fluxdensity,spix0,spix1,spix2 = lib_mepi.convert_flux_model(np.linspace(0.9,2,200)*1e9,a,b,c,d)
                    casa.setjy(vis = ms_cal_file, field = cal, usescratch = True, standard = 'manual', \
                        spix = [spix0, spix1, spix2, 0], fluxdensity = fluxdensity, reffreq = '%f Hz'%(reffreq))
            elif cal == 'J1331+3030':
                model = lib_mepi.polcal_model(ms_cal.band)
                I, alpha, reffreq = model['I'], model['alpha'], model['reffreq']
                polfrac, polangle, rm = model['polfrac'], model['polangle'], model['rm']
                log.info(f'-- setting {ms_cal.band}-band model for polarisation calibrator {cal}: {model}')
               # include ionospheric RM from spinifex - TODO only implemented for 3C286
                if cfg.get('iono_rm', False): # do this if iono_rm is provided, otherwise False
                    # loop over scans to correct RM
                    from casatools import quanta
                    reffreq_hz = quanta().convert(reffreq, 'Hz')['value']
                    with lib_ms.open_table(ms_cal_file + '::SPECTRAL_WINDOW') as t:
                        freqs = t.getcol('CHAN_FREQ').flatten()
                    iono = lib_mepi.ionosphere_rm_scans(ms_cal_file, cal, cfg.get('iono_dir'))
                    with open(os.path.join(cfg['path_sols'], f'{cal}_iono_rm.json'), 'w') as fh:  # used by pol_check
                        json.dump(iono, fh)
                    for scan, rm_iono in iono.items():
                        pa = lib_mepi.add_faraday_to_polangle(polangle, reffreq_hz, rm_iono, freqs)
                        casa.setjy(vis=ms_cal_file, field=cal, scan=str(scan), selectdata=True, usescratch=True,
                                   standard='manual', fluxdensity=[I, 0, 0, 0], spix=alpha, reffreq=reffreq,
                                   polindex=polfrac, polangle=pa, rotmeas=rm)
                else:
                    # no rm - single setjy call
                    casa.setjy(vis=ms_cal_file, field=cal, usescratch = True, standard = 'manual', \
                            fluxdensity=[I,0,0,0], spix=alpha, reffreq=reffreq, polindex=polfrac, polangle=polangle, rotmeas=rm)
            else:
                print("Unknown calibrator ", cal)
                sys.exit()

    ################################################################
    ### Bandpass calibration
    with w.if_todo("bandpass_cal"):
        log.info('Bandpass calibration...')
        casa.flagmanager(vis=ms_cal_file, mode='save', versionname='PreBP')

        lib_runcode.run_aoflagger.run(f"-strategy {lib_runcode.aoflagger_strategy1} -column DATA {ms_cal_file}")
        lib_mepi.print_flags(ms_cal_file)
        lib_runcode.run_aoflagger.run(f"-strategy {lib_runcode.aoflagger_strategy1} -column DATA {ms_cal_file}") # twice
        lib_mepi.print_flags(ms_cal_file)

        for cc in range(2):
            log.info(f'Calibration cycle {cc+1}')
            # Pre gaincal
            casa.gaincal(vis=ms_cal_file, field=BandPassCal, caltable=tab['Ginit'], gaintype='G', calmode='ap', 
                        refant=ref_ant, solint='int', spw=ms_cal.get_good_spw(), solnorm=True)
            lib_runcode.run_ragavi.run(f'--table {tab["Ginit"]} --plotname {cfg['path_plots']}/cal_BP-Ginit-cc{cc}.png')
            # plotms(vis=tab['Ginit'], coloraxis='antenna1', xaxis='time', yaxis='phase')
            # Delay calibration (fast to track the ionosphere)
            casa.gaincal(vis=ms_cal_file, field=BandPassCal, caltable=tab['K'], gaintype='K', 
                        gaintable=[tab['Ginit']], refant=ref_ant, solint='32s')
            lib_runcode.run_ragavi.run(f'--table {tab["K"]} --plotname {cfg['path_plots']}/cal_BP-K-cc{cc}.png')
            # plotms(vis=tab['K'], coloraxis='antenna1', xaxis='time', yaxis='delay') # all plotms should be run separately in a casa session
            # one can now combine the scans and use different B as diagnostics
            casa.bandpass(vis=ms_cal_file, field=BandPassCal, caltable=tab['B'], bandtype='B', 
                        gaintable=[tab['Ginit'], tab['K']], combine='scan', solint='inf', refant=ref_ant)
            lib_runcode.run_ragavi.run(f'--table {tab["B"]} --plotname {cfg['path_plots']}/cal_BP-B-cc{cc}.png')
            # plotms(vis=tab['B'], coloraxis='antenna1', xaxis='freq', yaxis='amp')
            # plotms(vis=tab['B'], coloraxis='antenna1', xaxis='freq', yaxis='phase')
            # phases first (32 s), then amplitudes per scan with these phases applied: without Gp, phase wander
            # within the scan decorrelates the solint=inf average and biases |Ga| low (flux scale up to ~8% high)
            casa.gaincal(vis=ms_cal_file, field=BandPassCal, caltable=tab['Gp'], gaintype='G', calmode='p',
                        gaintable=[tab['B'],tab['K']], interp=['linear,linearflag'], refant=ref_ant, solint='32s')
            lib_runcode.run_ragavi.run(f'--table {tab["Gp"]} --yaxis phase --plotname {cfg['path_plots']}/cal_BP-Gp-cc{cc}.png')
            # plotms(vis=tab['Gp'], coloraxis='antenna1', xaxis='time', yaxis='phase', xconnector='line')
            casa.gaincal(vis=ms_cal_file, field=BandPassCal, caltable=tab['Ga'], gaintype='G', calmode='a',
                        gaintable=[tab['B'],tab['K'],tab['Gp']], interp=['linear,linearflag','linear,linearflag','linear,linearflag'], refant=ref_ant)
            lib_runcode.run_ragavi.run(f'--table {tab["Ga"]} --yaxis amplitude --plotname {cfg['path_plots']}/cal_BP-Ga-cc{cc}.png')
            # plotms(vis=tab['Ga'], coloraxis='antenna1', xaxis='time', yaxis='amp', xconnector='line')
            if cc == 0:
                casa.applycal(vis=ms_cal_file, interp=['linear,linearflag', 'nearest', 'nearest'], flagbackup=False, 
                            gaintable=[tab['B'],tab['K'],tab['Gp'],tab['Ga']]) # apply to all fields for better rfi flagging
                lib_runcode.run_shadems.run(f"-x FREQ -y CORRECTED_DATA:amp --field {BandPassCal} --corr XX,YY --png '{cfg['path_plots']}/Bandpass-amp.png' {ms_cal_file}")
                lib_runcode.run_shadems.run(f"-x FREQ -y CORRECTED_DATA:phase --field {BandPassCal} --corr XX,YY --png '{cfg['path_plots']}/Bandpass-ph.png' {ms_cal_file}")
                
                lib_runcode.run_aoflagger.run(f"-strategy {lib_runcode.aoflagger_strategy2} -column CORRECTED_DATA {ms_cal_file}")
                casa.flagdata(vis=ms_cal_file, mode="rflag", datacolumn="residual", field=BandPassCal, quackinterval=0.0, timecutoff=4.0, freqcutoff=3.0, extendpols=False, flagbackup=False, outfile="",overwrite=True, extendflags=False)
                casa.flagdata(vis=ms_cal_file, mode='extend', datacolumn='residual', field=BandPassCal, growtime=80, growfreq=80, flagbackup=False)
                lib_mepi.print_flags(ms_cal_file)

                lib_runcode.run_shadems.run(f"-x FREQ -y CORRECTED_DATA:amp --field {BandPassCal} --corr XX,YY --png '{cfg['path_plots']}/Bandpass-amp-flag.png' {ms_cal_file}")
                lib_runcode.run_shadems.run(f"-x FREQ -y CORRECTED_DATA:phase --field {BandPassCal} --corr XX,YY --png '{cfg['path_plots']}/Bandpass-ph-flag.png' {ms_cal_file}")
                lib_runcode.run_shadems.run(f"-x CORRECTED_DATA:phase -y CORRECTED_DATA:amp --field {BandPassCal} --corr XX,YY --png '{cfg['path_plots']}/Bandpass_ampph-flag.png' {ms_cal_file}")

    #############################################
    ### Leackage calibration
    with w.if_todo("leakage_cal"):
        log.info('Leackage calibration...')
        casa.flagmanager(vis = ms_cal_file, mode = 'save', versionname = f'PreLeak')

        # plot and flagging
        casa.applycal(vis=ms_cal_file, interp=['linear,linearflag'], flagbackup=False, 
                    field=BandPassCal, gaintable=[tab['B'],tab['K'],tab['Gp'],tab['Ga']])
        lib_runcode.run_shadems.run(f"-x FREQ -y CORRECTED_DATA:amp --field {BandPassCal} --corr XY,YX --png '{cfg['path_plots']}/Bandpass-cross-preleak.png' {ms_cal_file}")
        #casa.flagdata(vis=ms_cal_file, mode="rflag", datacolumn="corrected", field=BandPassCal, quackinterval=0.0, timecutoff=4.0, freqcutoff=3.0, extendpols=False, flagbackup=False, outfile="",overwrite=True, extendflags=False, correlation='XY,YX')
        #casa.flagdata(vis=ms_cal_file, mode='extend', datacolumn="corrected", field=BandPassCal, growtime=80, growfreq=80, flagbackup=False, growaround=True, flagnearfreq=True, correlation='XY,YX')
        #lib_mepi.print_flags(ms_cal_file)
        #os.system(f"{lib_runcode.shadems_command} -x FREQ -y CORRECTED_DATA:amp --field {BandPassCal} --corr XY,YX --png '{cfg['path_plots']}/Bandpass-cross-preleak-flag.png' {ms_cal_file} >> shadems.log")

        for cc in range(2):
            log.info(f'Calibration cycle {cc+1}')
            # Leackage on unpol calib
            casa.polcal(vis=ms_cal_file,
                caltable=tab['Df'],field=BandPassCal, poltype='Dflls', solint='inf', combine='scan',
                gaintable=[tab['B'], tab['K'], tab['Gp'], tab['Ga']], interp=['linear,linearflag'], refant=ref_ant)
            lib_runcode.run_ragavi.run(f'--table {tab["Df"]} --xaxis channel --yaxis amplitude --plotname {cfg['path_plots']}/cal_BP-Df-cc{cc}.png')
            # plotms(vis=tab['Df'], xaxis='frequency', yaxis='amplitude', coloraxis='antenna1')
            casa.flagdata(vis=tab['Df'], mode='tfcrop', datacolumn="CPARAM", quackinterval=0.0, ntime="60s", combinescans=True, timecutoff=4.0, freqcutoff=3.0, usewindowstats="both", flagbackup=False)
            lib_runcode.run_ragavi.run(f'--table {tab["Df"]} --xaxis channel --yaxis amplitude --plotname {cfg['path_plots']}/cal_BP-Df-cc{cc}-flag.png')
            # plotms(vis=tab['Df'], xaxis='frequency', yaxis='amplitude', coloraxis='antenna1')

            if cc == 0:
                casa.applycal(vis=ms_cal_file,field=BandPassCal, interp=['linear,linearflag','linear,linearflag'], flagbackup=False, 
                            gaintable=[tab['B'],tab['Df'],tab['K'],tab['Gp'],tab['Ga']])
                lib_runcode.run_shadems.run(f"-x FREQ -y CORRECTED_DATA:amp --field {BandPassCal} --corr XY,YX --png '{cfg['path_plots']}/Bandpass-cross-postleak.png' {ms_cal_file}") # check if the amp are reduced and no big waves/spikes should be there
                casa.flagdata(vis=ms_cal_file, mode="rflag", datacolumn="corrected", field=BandPassCal, quackinterval=0.0, timecutoff=4.0, freqcutoff=3.0, extendpols=False, flagbackup=False, outfile="",overwrite=True, extendflags=False, correlation='XY,YX')
                casa.flagdata(vis=ms_cal_file, mode='extend', datacolumn="corrected", field=BandPassCal, growtime=80, growfreq=80, flagbackup=False, growaround=True, flagnearfreq=True, correlation='XY,YX')
                lib_mepi.print_flags(ms_cal_file)
                lib_runcode.run_shadems.run(f"-x FREQ -y CORRECTED_DATA:amp --field {BandPassCal} --corr XY,YX --png '{cfg['path_plots']}/Bandpass-cross-postleak-flag.png' {ms_cal_file}") # check if the amp are reduced and no big waves/spikes should be there
                lib_runcode.run_shadems.run(f"-x ANTENNA1 -y CORRECTED_DATA:real --field {BandPassCal} --corr XY,YX --png '{cfg['path_plots']}/Bandpass-cross-ant.png' {ms_cal_file}") #important check for chosing the reference antenna, make sure that no antenna with extreme leakage is chosen  

        # re-do BP to use better flags - usually it gives worse results...
        #log.info(f'Re-doing bandpass calibration with better flags...')
        #casa.bandpass(vis=ms_cal_file, field=BandPassCal, caltable=tab['B'], bandtype='B', combine='scan', solint='inf',
        #              gaintable=[tab['Df'],tab['K'],tab['Ginit']], interp=['linear,linearflag'], refant=ref_ant)
        #os.system(f'{ragavi_command} --table {tab['B']} --plotname {cfg['path_plots']}/cal_BP-B-ccFINAL.png >> ragavi.log')
        # plotms(vis=tab['B'], coloraxis='antenna1', xaxis='freq', yaxis='amp')
        # plotms(vis=tab['B'], coloraxis='antenna1', xaxis='freq', yaxis='phase')
        #os.system(f"{shadems_command} -x FREQ -y CORRECTED_DATA:amp --field {BandPassCal} --corr XX,YY --png '{cfg['path_plots']}/Bandpass-amp-FINAL.png' {ms_cal_file} >> shadems.log")
        #os.system(f"{shadems_command} -x FREQ -y CORRECTED_DATA:phase --field {BandPassCal} --corr XX,YY --png '{cfg['path_plots']}/Bandpass-ph-FINAL.png' {ms_cal_file} >> shadems.log")

    ############################################################################
    # Bootrap secondary calibrator
    with w.if_todo("secondary_cal"):
        log.info('Bootstrapping secondary calibrator...')
        casa.flagmanager(vis = ms_cal_file, mode = 'save', versionname = f'PreSec')

        for cc in range(3):
            log.info(f'Calibration cycle {cc+1}')
            casa.gaincal(vis=ms_cal_file, caltable=tab['Ksec'], field=PhaseCal, gaintype='K', \
                        gaintable=[tab['B'], tab['Df'], tab['Ga']], interp=['linear,linearflag', 'linear,linearflag'], refant=ref_ant)
            lib_runcode.run_ragavi.run(f'--table {tab["Ksec"]} --plotname {cfg['path_plots']}/cal_Sec-K-cc{cc}.png')
            # plotms(vis=tab['Ksec'], coloraxis='antenna1', xaxis='time', yaxis='delay', xconnector='line')
            casa.gaincal(vis=ms_cal_file, caltable=tab['Gpsec'], field=PhaseCal, gaintype='G', calmode='p', \
                        gaintable=[tab['B'], tab['Df'], tab['Ga'], tab['Ksec']], interp=['linear,linearflag', 'linear,linearflag'], refant=ref_ant)
            lib_runcode.run_ragavi.run(f'--table {tab["Gpsec"]} --yaxis phase --plotname {cfg['path_plots']}/cal_Sec-Gp-cc{cc}.png')
            # plotms(vis=tab['Gpsec'], coloraxis='antenna1', xaxis='time', yaxis='phase', xconnector='line')
            casa.gaincal(vis=ms_cal_file, caltable=tab['Tsec'], field=PhaseCal, gaintype='T', calmode='a', solnorm=True, \
                        gaintable=[tab['B'], tab['Df'], tab['Ga'], tab['Ksec'], tab['Gpsec']], interp=['linear,linearflag', 'linear,linearflag'], refant=ref_ant) # scalar as it can be polarised
            lib_runcode.run_ragavi.run(f'--table {tab["Tsec"]} --yaxis amplitude --plotname {cfg['path_plots']}/cal_Sec-Ta-cc{cc}.png')
            # plotms(vis=tab['Tsec'], coloraxis='antenna1', xaxis='time', yaxis='amp', xconnector='line')

            if cc == 0:
                # image the secondary and selfcal to improve the local model
                casa.applycal(vis=ms_cal_file, field=PhaseCal, parang=True, flagbackup=False, interp=['linear,linearflag','linear,linearflag'], \
                            gaintable=[tab['B'], tab['Df'], tab['Ga'], tab['Ksec'], tab['Gpsec'], tab['Tsec']])
                # HE: added -no-reorder below, as otherwise WSClean seemed to set to zero the MODEL_DATA of all fields (including polcal) - this will be fixed in WSClean 3.9, then we can move to -reorder again.
                lib_runcode.run_wsclean.run(f'-name {img_dir_phasecal}/{PhaseCal}-selfcal -no-reorder -parallel-deconvolution 1024 -parallel-gridding 64 \
                        -update-model-required -weight briggs -0.2 -size 8000 8000 \
                        -scale {pixelscale}arcsec -channels-out 12 -pol I -data-column CORRECTED_DATA -niter 1000000 -mgain 0.8 -join-channels \
                        -fit-spectral-pol 3 -deconvolution-channels 3 -auto-mask 5 -auto-threshold 3 -field {PhaseCal_id} {ms_cal_file}')

            if cc == 1:
                # flagging on residuals
                casa.applycal(vis=ms_cal_file, field=PhaseCal, parang=True, flagbackup=False, interp=['linear,linearflag','linear,linearflag'], \
                            gaintable=[tab['B'], tab['Df'], tab['Ga'], tab['Ksec'], tab['Gpsec'], tab['Tsec']])
                lib_runcode.run_shadems.run(f"-x FREQ -y CORRECTED_DATA:amp --field {PhaseCal} --corr XX,YY --png '{cfg['path_plots']}/Phasecal.png' {ms_cal_file}") # check if the amp are reduced and no big waves/spikes should be there
                casa.flagdata(vis=ms_cal_file, mode="rflag", field=PhaseCal, datacolumn="residual", quackinterval=0.0, timecutoff=4.0, freqcutoff=3.0, extendpols=False, flagbackup=False, outfile="",overwrite=True, extendflags=False)
                casa.flagdata(vis=ms_cal_file, mode='extend', field=PhaseCal, datacolumn='residual', growtime=80, growfreq=80, flagbackup=False, growaround=True, flagnearfreq=True)
                lib_mepi.print_flags(ms_cal_file)
                lib_runcode.run_shadems.run(f"-x FREQ -y CORRECTED_DATA:amp --field {PhaseCal} --corr XX,YY --png '{cfg['path_plots']}/Phasecal-flag.png' {ms_cal_file}") # check if the amp are reduced and no big waves/spikes should be there
                lib_runcode.run_shadems.run(f"-x uv -y CORRECTED_DATA:phase -c ANTENNA1 --corr XX,YY --field {PhaseCal} --png '{cfg['path_plots']}/Phasecal_uvphase_XXYY.png' {ms_cal_file}") # phase against uv-dsitance plot for the gain calibrator. Check both: scatter of phase per baseline (should be managable ~20deg) and if all long baselines are flagged (if the case need to adjust flagging again) 

    ##############################################################################
    # Solve for polarization alignment
    with w.if_todo("pol_cal"):
        log.info('Solving for polarization alignment...')
        casa.flagmanager(vis=ms_cal_file, mode='save', versionname='PrePol')

        for cc in range(2):
            log.info(f'Calibration cycle {cc+1}')
            casa.gaincal(vis=ms_cal_file, caltable=tab['Kpol'], field=PolCal, gaintype='K', interp=['linear,linearflag','linear,linearflag'], \
                        gaintable=[tab['B'], tab['Df'], tab['Ga'], tab['Gpsec'], tab['Tsec']], refant=ref_ant, solint='32s')
            lib_runcode.run_ragavi.run(f'--table {tab["Kpol"]} --plotname {cfg['path_plots']}/cal_Pol-K-cc{cc}.png')
            # plotms(vis=tab['Kpol'], coloraxis='antenna1', xaxis='time', yaxis='delay')
            # here we can use also secT to trace slow variations in the amp
            casa.gaincal(vis=ms_cal_file, caltable=tab['Gppol'], field=PolCal, gaintype='G', calmode='p', interp=['linear,linearflag','linear,linearflag'], 
                        gaintable=[tab['B'], tab['Df'], tab['Ga'], tab['Tsec'], tab['Kpol']], refant=ref_ant, solint='32s')
            lib_runcode.run_ragavi.run(f'--table {tab["Gppol"]} --yaxis phase --plotname {cfg['path_plots']}/cal_Pol-Gp-cc{cc}.png')
            # plotms(vis=tab['Gppol'], coloraxis='antenna1', xaxis='time', yaxis='phase', xconnector='line')

            casa.applycal(vis=ms_cal_file, field=PolCal, parang=True, flagbackup=False, interp=['linear,linearflag','linear,linearflag'], \
                    gaintable=[tab['B'], tab['Df'], tab['Ga'], tab['Tsec'], tab['Kpol'], tab['Gppol']])

            if cc == 0:
                lib_runcode.run_shadems.run(f"-x FREQ -y CORRECTED_DATA:amp --field {PolCal} --corr XY,YX --png '{cfg['path_plots']}/PolCal-cross-preXf.png' {ms_cal_file}")
                casa.flagdata(vis=ms_cal_file, mode="rflag", field=PolCal, datacolumn="residual", quackinterval=0.0, timecutoff=4.0, freqcutoff=3.0, extendpols=False, flagbackup=False, outfile="",overwrite=True, extendflags=False)
                casa.flagdata(vis=ms_cal_file, mode='extend', field=PolCal, datacolumn='residual', growtime=80, growfreq=80, flagbackup=False, growaround=True, flagnearfreq=True)
                lib_runcode.run_shadems.run(f"-x FREQ -y CORRECTED_DATA:amp --field {PolCal} --corr XY,YX --png '{cfg['path_plots']}/PolCal-cross-preXf-flag.png' {ms_cal_file}")

        # Xf that is constant within a scan, but it drift slowly with time, try not combining scans
        casa.polcal(vis=ms_cal_file, caltable=tab['Xf'], field=PolCal, poltype='Xf', solint='inf,10MHz', refant=ref_ant, interp=['linear,linearflag','linear,linearflag'],
        combine='', preavg=-1., gaintable=[tab['B'], tab['Df'], tab['Ga'], tab['Tsec'], tab['Kpol'], tab['Gppol']])
        lib_runcode.run_ragavi.run(f'--table {tab["Xf"]} --yaxis phase --plotname {cfg['path_plots']}/cal_Pol-Xf.png')
        # plotms(vis=tab['Xf'], xaxis='freq', yaxis='phase')
        log.info('Crosscal: Correcting for phase ambiguity')
        lib_sol.xyamb(log, xytab=tab['Xf'] ,xyout=tab['Xf_ambcorr'])
        lib_runcode.run_ragavi.run(f'--table {tab["Xf_ambcorr"]} --yaxis phase --plotname {cfg['path_plots']}/cal_Pol-Xfambcorr.png')
        # plotms(vis=tab['Xf_ambcorr'], xaxis='freq', yaxis='phase')

        log.info('Applying calibration to PolCal and test imaging...')
        # Final applycal to PolCal to check pol quality
        casa.applycal(vis=ms_cal_file, field=PolCal, parang=True, flagbackup=False, interp=['linear,linearflag','linear,linearflag', 'linear,linearflag'], \
                    gaintable=[tab['B'], tab['Df'], tab['Xf_ambcorr'], tab['Ga'], tab['Tsec'], tab['Kpol'], tab['Gppol']])
        lib_runcode.run_shadems.run(f"-x FREQ -y CORRECTED_DATA:amp --field {PolCal} --corr XY,YX --png '{cfg['path_plots']}/PolCal-cross-postXf.png' {ms_cal_file}") # check if the amp are reduced and no big waves/spikes should be there

        # test image of the polcal - no update model!
        lib_runcode.run_wsclean.run(f'-name {img_dir_polcal}/{PolCal}-selfcal -reorder -parallel-deconvolution 512 -parallel-gridding 64 \
                -no-update-model-required -weight briggs -0.2 -size 1000 1000 \
                -scale {pixelscale}arcsec -channels-out 12 -pol IQUV -data-column CORRECTED_DATA -niter 1000000 -mgain 0.8 -join-channels \
                -multiscale -fit-spectral-pol 3 -auto-mask 5 -auto-threshold 3 -field {PolCal_id} {ms_cal_file}')

        # Check the calibrated image of the polarisation calibrator against its model (warnings only)
        rm_iono = None
        iono_file = os.path.join(cfg['path_sols'], f'{PolCal}_iono_rm.json')
        if cfg.get('iono_rm', False):
            if os.path.exists(iono_file):
                with open(iono_file) as fh:
                    rm_iono = float(np.mean(list(json.load(fh).values())))  # image combines all scans
            else:
                log.warning(f'Polcal check: {iono_file} not found, comparing without ionosphere.')
        lib_mepi.check_polcal_image(f"{img_dir_polcal}/{PolCal}-selfcal", lib_mepi.polcal_model(ms_cal.band),
                                    rm_iono=rm_iono, plotfile=f"{cfg['path_plots']}/PolCal-check.png",
                                    txtfile=f"{cfg['path_plots']}/PolCal-check.txt")

    #####################################################################################
    # If the secondary is polarised we should re-do its calibration including Xf
    with w.if_todo("secondary_cal_2"):
        log.info('Re-doing secondary calibrator calibration including Xf...')
        casa.gaincal(vis=ms_cal_file, caltable=tab['Ksec'], field=PhaseCal, gaintype='K', refant=ref_ant, interp=['linear,linearflag','linear,linearflag', 'linear,linearflag'], \
                    gaintable=[tab['B'], tab['Df'], tab['Xf_ambcorr'], tab['Ga']])
        lib_runcode.run_ragavi.run(f'--table {tab["Ksec"]} --plotname {cfg['path_plots']}/cal_Sec-K-FINAL.png')
        casa.gaincal(vis=ms_cal_file, caltable=tab['Gpsec'], field=PhaseCal, gaintype='G', calmode='p', refant=ref_ant, interp=['linear,linearflag','linear,linearflag', 'linear,linearflag'], \
                    gaintable=[tab['B'], tab['Df'], tab['Xf_ambcorr'], tab['Ksec'], tab['Ga']])
        lib_runcode.run_ragavi.run(f'--table {tab["Gpsec"]} --yaxis phase --plotname {cfg['path_plots']}/cal_Sec-Gp-FINAL.png')
        # parang=True for polarised sources and Xf should also be applied, otherwise it absorbs part of the effect
        casa.gaincal(vis=ms_cal_file, caltable=tab['Tsec'], field=PhaseCal, gaintype='T', calmode='a', solnorm=True, refant=ref_ant, parang=True, interp=['linear,linearflag','linear,linearflag', 'linear,linearflag'], \
                    gaintable=[tab['B'], tab['Df'], tab['Xf_ambcorr'], tab['Ga'], tab['Ksec'], tab['Gpsec']])
        lib_runcode.run_ragavi.run(f'--table {tab["Tsec"]} --yaxis amplitude --plotname {cfg['path_plots']}/cal_Sec-Ta-FINAL.png')    
