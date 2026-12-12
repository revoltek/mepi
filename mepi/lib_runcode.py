from datetime import datetime
import os, sys
import subprocess
from mepi import lib_log, lib_cfg

log = lib_log.log
cfg = lib_cfg.cfg

class Run_command():
    def __init__(self, type):

        # external commands:
        if type == 'tricolour':
            self.command = 'tricolour'
            self.logname = 'tricolour'
        elif type == 'shadems':
            self.command = 'shadems --no-lim-save'
            self.logname = 'shadems'
        elif type == 'aoflagger':
            self.command = 'aoflagger -v -j 64'
            self.logname = 'aoflagger'
        elif type == 'wsclean':
            self.command = 'wsclean -j 64'
            self.logname = 'wsclean'
        elif type == 'mask_ms':
            self.command = os.path.join(cfg['mepi_dir'], 'bin/mask_ms.py')
            self.logname = 'mask_ms'
        elif type == 'ragavi':
            self.command = 'ragavi-gains'
            self.logname = 'ragavi'
        elif type == 'crystalball':
            self.command = 'crystalball'
            self.logname = 'crystalball'
        elif type == 'facetselfcal':
            self.command = 'facetselfcal'
            self.logname = 'facetselfcal'
        elif type == 'dp3':
            self.command = 'DP3'
            self.logname = 'DP3'
        # RM synthesis (RM-Tools and mepi's rmscripts, run with the python that runs mepi)
        elif type in ('rmsynth3d', 'rmclean3d'):
            self.command = type
            self.logname = type
        elif type == 'rmpeakfit':
            self.command = 'rmtools_peakfitcube'
            self.logname = 'rmtools_peakfitcube'
        elif type in ('wsclean2rmtool', 'clipmap', 'fractpol'):
            self.command = f"{sys.executable} {os.path.join(cfg['mepi_dir'], 'rmscripts', type + '.py')}"
            self.logname = type

    def run(self, params, logname=None, cwd=None):
        """
        Run an external command, writing stdout and stderr to a log file under cfg['path_logs'].

        Parameters
        ----------
        params : str
            Parameters to run (passed to subprocess with shell=True if str).
        logname : str, optional
            Base name for the log file (without extension). Defaults to the
            first word of the command.
        cwd : str, optional
            Working directory to run the command in. Defaults to None (current directory).

        Raises
        ------
        RuntimeError
            If the command returns a non-zero exit code.
        """

        params = ' '.join(params.split()) # normalize whitespace
        cmd = self.command + ' ' + params

        if logname is None:
            logname = self.logname

        logdir = os.path.abspath(cfg['path_logs'])
        logfile = os.path.join(logdir, f'{logname}.log')

        shell = isinstance(cmd, str)
        log.info(f'Running: {cmd if shell else " ".join(cmd)}')

        with open(logfile, 'a') as fh:
            result = subprocess.run(cmd, shell=shell, stdout=fh, stderr=subprocess.STDOUT, cwd=cwd)

        if result.returncode != 0:
            msg = f'Command failed (exit {result.returncode}): {cmd if shell else " ".join(cmd)}'
            msg += f'\nSee log file: {logfile}'
            log.error(msg)
            raise RuntimeError(msg)

run_wsclean = Run_command('wsclean')
run_tricolour = Run_command('tricolour')
run_shadems = Run_command('shadems')
run_aoflagger = Run_command('aoflagger')
run_mask_ms = Run_command('mask_ms')
run_ragavi = Run_command('ragavi')
run_crystalball = Run_command('crystalball')
run_dp3 = Run_command('dp3')
run_facetselfcal = Run_command('facetselfcal')
run_rmsynth3d = Run_command('rmsynth3d')
run_rmclean3d = Run_command('rmclean3d')
run_rmpeakfit = Run_command('rmpeakfit')
run_wsclean2rmtool = Run_command('wsclean2rmtool')
run_clipmap = Run_command('clipmap')
run_fractpol = Run_command('fractpol')

# some parsets
aoflagger_strategy1 = os.path.join(cfg['mepi_dir'], 'parsets/aoflagger_StokesI.lua')
aoflagger_strategy2 = os.path.join(cfg['mepi_dir'], 'parsets/aoflagger_StokesQUV.lua')
rfimask = os.path.join(cfg['mepi_dir'], 'parsets/meerkat.rfimask.npy') # ok for UHF and L bands