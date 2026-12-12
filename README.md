# MeerKAT Pipeline (MePi)

A container file with all required softwares and packages can be found at docker://tpasini/mepi:latest

To run the singularity one can use (for instance):

`singularity build ~/MeerKATpol.simg docker://tpasini/mepi:latest`

`singularity shell --pid --writable-tmpfs --cleanenv -B /homes/fdg,/local/work/fdg,/iranet/groups/ulu/fdg/,/iranet/groups/lofar/containers/ ~/MeerKATpol.simg`

For UHF, L and S band the data must have X and Y flipped using the script "correct_parang.py" by Ben Hugo
https://github.com/bennahugo/LunaticPolarimetry/blob/master/correct_parang.py

`/usr/bin/python3 correct_parang.py -f {field_id} --noparang --applyantidiag MSFILE`

the script writes the output in the CORRECTED_DATA column and needs to be run *for each field*. The corrected data needs to be split after the correction. Note that in the latest version of the pipeline, this is done automatically.

Visibility plots are done with shadems https://github.com/ratt-ru/shadeMS
Solution plots are done with ragavi-gains https://github.com/ratt-ru/ragavi

The pipeline can be run with:

`mepi.py mepi.conf --log-level DEBUG`

with mepi.conf as the one in this repository.

## Multiple phase calibrators

- The secondaries are solved one at a time and appended to the same tables (`Ksec`, `Gpsec`, `Tsec`): `Tsec` has `solnorm=True`, so a joint solve would mix their flux scales. Each secondary is imaged separately to update its model.
- In `splittgt` each target gets the solutions of its own calibrator (explicit `gainfield`), taken from the phase-calibrator scans just before and after it (`lib_ms.target_phasecal_map`).
- A polarisation or bandpass calibrator that is also a gaincal is solved as a secondary but not imaged: it keeps its full-Stokes `setjy` model.
- `exclude_targets = ['NAME', ...]` skips those TARGET fields in `splittgt`.

## Polarisation calibration

- **Models** of 3C286 and 3C138 (`lib_polcal.py`): EVPA from Perley et al. 2026 (arXiv:2603.09001), fractional polarisation from the same paper, Stokes I from Perley & Butler 2017; valid in UHF, L and S. The previous 3C286 model (33° at L, constant at UHF) biased the angles by 4–9° at L and up to 30° at UHF.
- **Ionospheric rotation.** With linear feeds `Xf` cannot absorb a Q↔U rotation: an ionospheric RM of the polcal scan missing from its model flips `Xf` by 180° where model and data U differ in sign. `polcal_iono_rm` (rad/m²) adds it to the model; with `'fit'`, `Xf` is solved, the RM is measured on the calibrated polcal (`lib_polcal.measure_rotation`) and `Xf` is solved again with it in the model.
- **X-Y phase ambiguity** (`lib_sol.xyamb`): `Xf` is made continuous in frequency (doubled phase unwrapped), and the global 180° branch is the one found by the solver where the model U is far from zero. Channels more than 20° off their neighbours (RFI) are replaced by interpolation, not flagged, so that `applycal` does not flag the target data there.
- **Check** (`lib_mepi.check_polcal_image`): after `pol_cal`, the IQUV channel images of the polcal are compared with its model (rotated by the RM used for `Xf`); deviations beyond 3° in angle, 5% in fraction or Stokes I, or 0.1% in V/I are logged as warnings (`Plots/PolCal-check.txt`).

# RM

## Ionospheric RM

* Polarisation calibrator: see `polcal_iono_rm` above.
* Targets: `iono_rm_target = True` corrects the averaged target MS in `splittgt` with DP3, using the RM from [spinifex](https://spinifex.readthedocs.io) (in `<path_sols>/<target>_ionosphere_rm.h5`; `iono_dir` caches the ionospheric maps). Check the spinifex values against the RM fitted on the polcal before relying on them.

## Wsclean

First see the expected parameters of the RM synthesis. The `-e` option is the same of the `-channels-out` in `wsclean`:

`RMparms.py -e XXX XXX.MS`

**note**: A large number of channel is useful to flag narrow frequency ranges that are bad, this is important in Lband. Also having a large number of channels is useful in regions with high S/N to get a more precise RM and P. Otherwise enough channels to have a larger range than the `-l` in the `rmsynth3d` is the only requirement.

Example:

`wsclean -j 64 -name img/xxx -no-update-model-required -pol QU -reorder -parallel-reordering 5 -parallel-gridding 64 -parallel-deconvolution 1024 -baseline-averaging 12 -size 1500 1500 -scale 2arcsec -weight briggs -0.5 -minuv-l 80.0 -beam-size XXX -taper-gaussian XXXarcsec -niter 25000 -mgain 0.75 -nmiter 12 -join-channels -channels-out XXX -join-polarizations -squared-channel-joining -fit-rm XXX.MS > wsclean_QU.log`

**note**: best would be not to force a common restoring beam (and no tapering) but to convolve in the preprocess to the same beam
Note:
* Use -fit-rm
* Use -squared-channel-join
* Do not use -multiscale (it cannot work with square channel join)

## Preprocess
create cubes, freq and noise files and flag bad chans and flag channes with an outlier major axis beam (check the histograms):

`wsclean2rmtool.py -f freqs.dat -n noise.dat --flag 5 --flag-beam 5 ../IMG/xxx`

TODO: possible rebin of images

## Do synthesis + clean
input: FITS files, an ASCII file containing a list of channel frequencies and an ASCII file containing a list of noises
Decide carefully the -l based on the desired outcome and expectations, -s can be reduced from 10. Instead of -s one can define a specific sampling in Faraday space with -d.

More info: https://github.com/CIRADA-Tools/RM-Tools/wiki/RMsynth3D

`rmsynth3d -v -l 200 -s 10 -n noise.dat -w variance -o rmtoolsynth StokesQ.fits StokesU.fits freqs.dat`

TODO: add spidx? add -r? Optimise the resolution of the RMSF (as per Rudnick & Cotton).

Find the noise in P to limit the clean, the region should be away from sources:

`findPnoise.py rmtoolsynthFDF_tot_dirty.fits region.reg`

Do clean, set the noise to 6x the output of the previous script

`rmclean3d -v --ncores 64 --chunk 10000 -o rmtoolclean -c xxx rmtoolsynthFDF_tot_dirty.fits rmtoolsynthRMSF_tot.fits`

## Postprocess
create the smoothed RM map + angle map

`rmtools_peakfitcube -v -p rmtoolsynthFDF_tot_dirty.fits freqs.dat rmtoolpfc`

Output:

**ampPeakPIfitEff** and **dAmpPeakPIfit**: Polarized intensity found by fitting the peak. Corrected for polarization bias if snrPIfit > 5. Correction formula is PI_eff = sqrt(PI^2 - 2.3*dFDFth^2). And error in polarized intensity.

**polAngle0Fit_deg** and **dPolAngle0Fit_deg**: Derotated polarization angle (i.e. the angle at the point of emission), calculated by subtracting phiPeakPIfit_rm2*lam0Sq_m2 from the polarization angle above and error.

**phiPeakPIfit_rm2** and **dphiPeakPIfit_rm2**: Faraday depth found by fitting the peak and error.

**snrPIfit**: Signal to noise ratio in the (fitted) polarized intensity. Calculated as the ratio of polarized intensity (without bias correction) to theoretical noise.

**dFDFcorMAD**: Estimated noise in the Faraday depth spectrum, computed using the median deviation from the median (MADFM) of polarized intensity in the spectrum as described above, and then correcting to be equivalent to a Gaussian sigma.

QU fitting canbe run only in 1D

Use the noise derived from `findPnoise.py` to clip all maps, typicially at 6 times.
`clipmap.py --noise xxx -s 6 -p ampPeakPIfitEff.fits ampPeakPIfitEff.fits phiPeakPIfit_rm2.fits polAngle0Fit_deg.fits`

To make a fractional polarisation map one can use
`fractpol.py I-MFS-image.fits ampPeakPIfitEff-blanked.fits`

TODO: taglio su I>3sigma - hales2012
