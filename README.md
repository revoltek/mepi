# MeerKAT Pipeline (MePi)

A container file with all required softwares and packages can be found at docker://tpasini/pol_meerkat:latest

To run the singularity one can use (for instance):

`singularity build ~/MeerKATpol.simg docker://tpasini/pol_meerkat:latest`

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

# RM

## Ionospheric RM (`iono_rm`)

Setting `iono_rm = True` in the config adds the ionospheric Faraday rotation to the model of the polarisation calibrator 3C286 (J1331+3030):

* in the `set_flux_model` step, [spinifex](https://spinifex.readthedocs.io) is used to get the mean ionospheric RM for each 3C286 scan  and `setjy` is run per scan with `RM_iono * lambda^2` added to the model polarisation angle
* this only changes the calibrator model; the target data are corrected separately with `iono_rm_target` (below)

With linear feeds the X-Y phase solution depends only weakly on the model angle, so the effect on the calibration is small. Calibrated data, including the 3C286 image, still contain the ionospheric rotation.

Setting `iono_rm_target = True` corrects the target for the ionospheric Faraday rotation in the `splittgt` step, so all self-calibration steps use corrected data:

* spinifex computes the RM per antenna every 60 s towards the target and writes it to `<path_sols>/<target>_ionosphere_rm.h5`
* DP3 applies it (`rotationmeasure000`, inverted) to the DATA column of the averaged per-target MS; the full-resolution target MS is not changed
* the averaged MS is marked as corrected (MS keyword `MEPI_IONO_RM`), so the correction is never applied twice

The two switches are independent. Check the spinifex values against the data (e.g. the 3C286 angles with `pol_check`) before using them: facetselfcal's own documentation notes that spinifex RMs were not supported by MeerKAT data in their tests.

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
