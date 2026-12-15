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

# RM

## Ionospheric RM

Both use [spinifex](https://spinifex.readthedocs.io); `iono_dir` caches the ionospheric maps.

* `iono_rm = True`: adds the ionospheric RM of each 3C286 scan to its model angle in `set_flux_model` (values in `<path_sols>/J1331+3030_iono_rm.json`, also used by `pol_check`)
* `iono_rm_target = True`: corrects the averaged target MS in `splittgt` with DP3 (RM in `<path_sols>/<target>_ionosphere_rm.h5`)

Check the spinifex values against the 3C286 angles (`pol_check`) before relying on them.

## Final products

The `finalproducts` step (after `facetselfcal`) applies the last facetselfcal solutions and makes, per target, in `<path_imgs>/<target>_final/`: `full` (I+QU, robust 0), `taper20` (I+QU, robust 0, 20" taper) and `hires` (I, robust -1). For `full` and `taper20` it also runs the RM synthesis chain below (crop box and noise estimate included; peak-fit maps blanked where `snrPIfit` < 5, the S/N above which RM-Tools corrects the polarization bias). If facetselfcal ran with `facetselfcal_dde = True` (direction-dependent, for fields with several bright sources; can be set per target), the images use the facets and solutions of its last cycle instead. Settings: `finalproducts_*` in `mepi.conf`.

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
* Alternative (WSClean >= 3.8, used in `finalproducts`): `-join-polarizations -join-channels -rm-deconvolution -multiscale`, which deconvolves in Faraday-depth space; no `-fit-rm`, `-squared-channel-joining` or other spectral fitting with it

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
