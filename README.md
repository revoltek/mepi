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

## Multiple phase calibrators

A single MS can contain several phase calibrators, e.g. survey blocks where pairs of targets share a gain calibrator.
- The secondaries are solved one at a time and appended to the same tables (`Ksec`, `Gpsec`, `Tsec`). `Tsec` uses `solnorm=True`, so a joint solve would normalise over all calibrators together and transfer flux-scale errors between them.
- Each secondary is imaged separately to update its model.
- In `splittgt`, every target receives the solutions of its own calibrator through an explicit `gainfield`. The calibrator is taken from the scan sequence: the phase-calibrator scans just before and after the target (`lib_ms.target_phasecal_map`).

**Calibrator that is also a gaincal.** If the polarisation (or bandpass) calibrator is also the phase calibrator of a nearby target, it is solved as a secondary like the others but it is not imaged: it keeps its analytic full-Stokes `setjy` model, which a Stokes-I `wsclean` model would otherwise overwrite before `Kpol`, `Gppol` and `Xf`.

**Excluding targets.** `exclude_targets = ['NAME', ...]` in the config skips those TARGET fields in `splittgt` (e.g. fields observed by mistake).

## Polarisation calibrator models (3C286, 3C138)

The models are in `mepi/lib_polcal.py`. They are evaluated on the frequencies of the MS and converted at run time into the CASA `setjy` expansions, so they work in UHF, L and the S sub-bands.

| Quantity | Source | Notes |
|---|---|---|
| EVPA | Perley et al. 2026, arXiv:2603.09001: 3C286 eqs. 9–10, 3C138 eqs. 11–12 | Ionosphere-corrected, referenced to Venus and Mars |
| Fractional polarisation | Read from Figs. 12–13 of the same paper; Perley & Butler 2013 above 2 GHz | Uncertainty ~0.2–0.3% |
| Stokes I | Perley & Butler 2017 | |

**Change from the previous version.**
- The old 3C286 model used 33° at L-band and a constant 23.8° (RM 0.12 rad/m²) at UHF.
- 3C286 actually rotates from about 24° to 29° across L-band, and from about −5° to +26° across UHF, where it also depolarises to ~2% at the bottom of the band.
- The old model biased the absolute angles by 4–9° at L-band and by up to 30° at UHF. It also put a spurious RM on every target, of about −1 rad/m² (L) and −2.5 rad/m² (UHF).

**3C138** is variable (flares in 2002–2010 and 2025). Perley et al. find its polarisation below 4 GHz unchanged since 2010. Do not use it for the flux scale.

**CASA conventions** (checked with `setjy`):
- `spix` uses log10(ν/ν0);
- `polindex` and `polangle` are polynomials in (ν−ν0)/ν0;
- `rotmeas` is relative to `reffreq`.

**Ionospheric rotation.** With linear feeds the X-Y phase (`Xf`) cannot absorb a rotation between Q and U: an ionospheric RM during the polcal scan that is missing from the model stays in the calibrated polcal angles, and where model and data Stokes U have opposite signs it flips `Xf` by 180°. `polcal_iono_rm` (rad/m²) adds an absolute rotation RM·λ² to the polcal model. With `polcal_iono_rm = 'fit'` the pipeline solves `Xf`, measures the polcal angle against the model (`lib_polcal.measure_rotation`: Δχ = a + RM·λ² from CORRECTED vs MODEL visibilities), sets the model with the fitted RM and solves `Xf` again. Both fits (RM and offset `a`, an absolute-angle check) are logged. On the MAGPIE pilot the fitted RMs (−1.0 to −3.0 rad/m²) have the same sign and ordering as spinifex/IONEX predictions, which are 1–1.4 rad/m² larger in absolute value, and L and UHF blocks of similar epochs agree.

**X-Y phase ambiguity (`lib_sol.xyamb`).** The doubled phase 2φ is unwrapped along frequency, so the solution is continuous up to one global 180° branch; the branch is the one the solver found in the channels where the model U of the polcal is far from zero (weights |sin 2χ_model|). The previous version compared each channel with the band mean without wrapping at ±180° and flipped solutions that cross ±180°.

The models reproduce the literature curves to within 0.2° (EVPA) and 0.1% (fraction).

# RM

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
