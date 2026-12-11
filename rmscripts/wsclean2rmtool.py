#!/usr/bin/python3

import argparse
import os, re, glob, sys
from astropy.io import fits
import numpy as np
from astropy import units as u
from astropy.convolution import convolve_fft
from radio_beam import Beam, Beams
from radio_beam.utils import BeamError
import matplotlib
matplotlib.use("Agg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg as FigureCanvas
from astropy.wcs import WCS
try:
    from regions import Regions
except ImportError:
    Regions = None

class Channel:
    """
    The images of one frequency channel, one per Stokes parameter, e.g. {'Q': file, 'U': file}
    (optionally 'I'), or a single image such as {'I': mfs_file}.
    """
    def __init__(self, files, label=""):
        self.label = label
        self.files = files
        self.rms = None
        self.data, self.header = {}, {}
        for stokes, filename in files.items():
            with fits.open(filename) as hdul:
                self.data[stokes] = hdul[0].data
                self.header[stokes] = hdul[0].header.copy()
        ref = self.header[next(iter(files))]
        self.frequency = ref.get('CRVAL3', 0.0)
        self.beam = (ref.get('BMAJ', 0.0), ref.get('BMIN', 0.0), ref.get('BPA', 0.0))
        print(f"{self.label}: Loading channel: {', '.join(f'{k}={v}' for k, v in files.items())} - "
              f"freq: {self.frequency*1e-6:.1f} MHz - "
              f"beam: {self.beam[0]*3600:.1f}\" x {self.beam[1]*3600:.1f}\" @ {self.beam[2]:.1f} deg")

    def get_rms(self, max_iter=10, sigma_clip=5.0, convergence_tol=0.01):
        """
        Estimate the RMS noise from the median absolute deviation, iteratively clipping pixels above
        sigma_clip sigma until convergence. Returns the average of the Q and U RMS (cached).
        """
        if self.rms is not None:
            return self.rms  # cached value
        rms_q = self._estimate_rms_single(self.data['Q'], max_iter, sigma_clip, convergence_tol, "Q")
        rms_u = self._estimate_rms_single(self.data['U'], max_iter, sigma_clip, convergence_tol, "U")
        self.rms = (rms_q + rms_u) / 2.0
        print(f"{self.label}: Average RMS: {self.rms:.6e} (Q: {rms_q:.6e}, U: {rms_u:.6e})")
        return self.rms

    def _estimate_rms_single(self, data, max_iter, sigma_clip, convergence_tol, stokes):
        """Helper function to estimate the RMS of a single data array."""
        data = data[np.isfinite(data)]
        mask = np.ones(data.shape, dtype=bool)
        rms_prev = None
        for iteration in range(max_iter):
            masked_data = data[mask]
            median = np.median(masked_data)
            mad = np.median(np.abs(masked_data - median))
            rms = 1.4826 * mad  # convert MAD to RMS
            if rms_prev is not None and abs(rms - rms_prev) / rms_prev < convergence_tol:
                print(f"{self.label} ({stokes}): RMS converged after {iteration + 1} iterations: {rms:.6e}")
                break
            mask = np.abs(data - median) < sigma_clip * rms
            rms_prev = rms
        else:
            print(f"{self.label} ({stokes}): RMS estimation reached max iterations ({max_iter}): {rms:.6e}")
        return rms

    def convolve_to_resolution(self, target_beam):
        """
        Convolve all images of the channel to the target beam (major, minor, pa) in degrees.
        Each image is convolved from its own beam, so Stokes I may have a slightly different beam than Q/U.
        """
        target = Beam(major=target_beam[0]*u.deg, minor=target_beam[1]*u.deg, pa=target_beam[2]*u.deg)
        for stokes in self.data:
            header = self.header[stokes]
            current = Beam(major=header.get('BMAJ', 0.0)*u.deg, minor=header.get('BMIN', 0.0)*u.deg,
                           pa=header.get('BPA', 0.0)*u.deg)
            if current == target:
                print(f"{self.label} ({stokes}): beam already matches the target beam, skipping convolution")
                continue
            try:
                convolve_beam = target.deconvolve(current)
            except (ValueError, BeamError):
                print(f"{self.label} ({stokes}): beam {current.major.to(u.arcsec):.2f} x {current.minor.to(u.arcsec):.2f} "
                      f"@ {current.pa.to(u.deg):.1f} does not fit inside the target beam, cannot convolve")
                sys.exit(1)
            pixscale = abs(header.get('CDELT1', header.get('CD1_1', 1.0))) * u.deg
            kernel = convolve_beam.as_kernel(pixscale)
            print(f"{self.label} ({stokes}): convolving from {current.major.to(u.arcsec):.2f} x {current.minor.to(u.arcsec):.2f} "
                  f"to {target.major.to(u.arcsec):.2f} x {target.minor.to(u.arcsec):.2f}")
            data_2d = np.squeeze(self.data[stokes])
            convolved = convolve_fft(data_2d, kernel, preserve_nan=True, allow_huge=True)
            convolved *= (target.sr / current.sr).decompose().value  # keep Jy/beam: scale to the larger beam area
            self.data[stokes] = convolved.reshape(self.data[stokes].shape)
            header['BMAJ'], header['BMIN'], header['BPA'] = target_beam
        self.beam = target_beam

    def apply_mask(self, mask):
        """
        Crop all images to the bounding box of the mask (True for pixels to keep) and update the headers.
        """
        rows, cols = np.where(np.squeeze(mask))  # the region mask is (1, 1, ny, nx)
        if len(rows) == 0:
            raise ValueError("Mask contains no True pixels")
        min_row, max_row = rows.min(), rows.max()
        min_col, max_col = cols.min(), cols.max()
        for stokes in self.data:
            cropped = self.data[stokes][0, 0, min_row:max_row+1, min_col:max_col+1]
            self.data[stokes] = cropped.reshape(1, 1, *cropped.shape)
        self._update_header_for_crop(min_row, max_row, min_col, max_col, mask)
        print(f"{self.label}: Cropped to bounding box [{min_row}:{max_row+1}, {min_col}:{max_col+1}] - "
              f"new shape: {cropped.shape}")

    def _update_header_for_crop(self, min_row, max_row, min_col, max_col, original_mask):
        """Update the FITS headers of all images for the crop (dimensions and reference pixels)."""
        for header in self.header.values():
            header['NAXIS1'] = max_col - min_col + 1
            header['NAXIS2'] = max_row - min_row + 1
            if 'CRPIX1' in header:
                header['CRPIX1'] = header['CRPIX1'] - min_col
            if 'CRPIX2' in header:
                header['CRPIX2'] = header['CRPIX2'] - min_row
            header['HISTORY'] = 'Data cropped using DS9 region file'
            header['HISTORY'] = f'Cropped to [{min_row}:{max_row+1}, {min_col}:{max_col+1}]'
            header['HISTORY'] = f'Original mask had {np.sum(original_mask)} selected pixels'
            header['CROPPED'] = (True, 'Data has been cropped to bounding box')
            for key in ('DATAMIN', 'DATAMAX'):
                if key in header:
                    del header[key]

    def is_all_nan(self):
        """True if any of the images is entirely NaN."""
        return any(np.isnan(d).all() for d in self.data.values())

def parse_ds9_regions(region_file, wcs):
    """
    Parse DS9 region file and create a mask.
    
    Parameters:
    -----------
    region_file : str
        Path to DS9 region file
    wcs : astropy.wcs.WCS
        World coordinate system for the image (4D with Stokes and frequency axes)
        
    Returns:
    --------
    mask : numpy.ndarray
        Boolean mask array (True for pixels inside regions)
    """
    if Regions is None:
        raise ImportError("regions package not available. Install with: pip install regions")
    
    # Read the region file
    regions = Regions.read(region_file, format='ds9')
    
    # Create 2D WCS by dropping Stokes and frequency axes
    wcs_2d = wcs.celestial
    
    # Get spatial dimensions from WCS (last two axes in FITS order)
    ny, nx = wcs_2d.array_shape
    
    # Create 2D mask - start with all False (masked out)
    mask_2d = np.zeros((ny, nx), dtype=bool)
    
    # Convert regions to pixel coordinates and create mask
    for region in regions:
        # Convert to pixel region using 2D WCS
        pixel_region = region.to_pixel(wcs_2d)
        # Get mask for this region
        region_mask = pixel_region.to_mask(mode='center')
        if region_mask is not None:
            # Apply the region mask
            mask_2d |= region_mask.to_image((ny, nx)).astype(bool)
    
    # Expand to 4D mask (broadcast over Stokes and frequency axes)
    # Shape should be (1, 1, ny, nx) to match the data
    mask = mask_2d[np.newaxis, np.newaxis, :, :]
    
    return mask

def create_cube(data_list, outputfile, header):
    """
    Create a FITS cube from a list of input FITS files.
    Stacks 4D cubes along the frequency axis (axis 3 in FITS).
    Preserves the degenerate Stokes axis (axis 4 in FITS).
    """
    for i, data in enumerate(data_list):
        data_list[i] = data[0, 0, :, :]  # Extract spatial plane (ny, nx)
    # Stack along frequency axis
    cube_data = np.stack(data_list, axis=0)
    
    # Reshape to 4D: (1, 1, ny, nx) -> (1, nfreq, ny, nx)
    # Then transpose to FITS order: (1, 1, ny, nx, nfreq) requires shape (1, 1, ny, nx) repeated
    # FITS axis order is (naxis4, naxis3, naxis2, naxis1) = (stokes, freq, dec, ra)
    # NumPy order is reversed: (stokes, freq, ny, nx)
    cube_data = cube_data[np.newaxis, :, :, :]  # (1, nfreq, ny, nx)
    
    nfreq = cube_data.shape[1]
    header['NAXIS3'] = nfreq

    hdu = fits.PrimaryHDU(cube_data, header=header)
    hdu.writeto(outputfile, overwrite=True)
    print(f"Created cube: {outputfile} with shape {cube_data.shape}")

def plot_outlier_histogram(values, threshold, title, xlabel, filename):
    """
    Plot histogram of values with outlier threshold line.
    
    Parameters:
    -----------
    values : array_like
        Array of values to plot
    threshold : float
        Threshold value for outlier identification
    title : str
        Plot title
    xlabel : str
        X-axis label
    filename : str
        Output filename for the plot
    """
    print(f"Saving outlier histogram to {filename}...")
    try:
        fig = Figure(figsize=(10, 6))
        FigureCanvas(fig)
        ax = fig.add_subplot(111)
        ax.hist(values, bins=20, alpha=0.7, color='skyblue', edgecolor='black')
        ax.axvline(threshold, color='red', linestyle='--', linewidth=2,
                   label=f'Outlier threshold: {threshold:.2e}')
        ax.set_xlabel(xlabel)
        ax.set_ylabel('Number of channels')
        ax.set_title(title)
        ax.legend()
        ax.grid(True, alpha=0.3)
        fig.tight_layout()
        fig.savefig(filename, dpi=150, bbox_inches='tight')
        print(f"Saved outlier histogram to {filename}")
    except Exception as exc:
        print(f"Warning: failed to save outlier histogram {filename}: {exc}")

def main():
    parser = argparse.ArgumentParser(
        description="Organize WSClean Stokes Q and U channel images into cubes for RM-Tools, optionally with Stokes I"
    )
    parser.add_argument("name_qu", type=str, help="Base name for Q/U files (e.g., 'img/test')")
    parser.add_argument("--name-i", "-i", default="",
                        help="Base name of a separate WSClean Stokes I run with the same -channels-out (e.g. 'img/testI'): "
                             "writes a Stokes I cube of the same channels and the MFS image, convolved and cropped like Q/U")
    parser.add_argument("--output", "-o", default="", help="Base name for output files or use StokesQ.fits and StokesU.fits")
    parser.add_argument("--freq-file", "-f", default="", help="Output file for frequency list")
    parser.add_argument("--noise-file", "-n", default="", help="Estimate noise per channel and create noise files")
    parser.add_argument("--convolve", "-c", action="store_true", help="Convolve the images to the largest beam of the remaining channels (after --flag-beam)")
    parser.add_argument("--flag", type=float, default=0, help="Flag channels with noise above this threshold (in sigma) - default:0 (no flagging)")
    parser.add_argument("--flag-beam", type=float, default=0, help="Flag channels with beam major axis outliers above this threshold (in sigma) - default:0 (no flagging)")
    parser.add_argument("--mask-reg", type=str, default="", help="DS9 region file: crop the data to the bounding box of its regions")

    args = parser.parse_args()

    prefix = args.output + "_" if args.output != "" else ""
    output_q, output_u = prefix + "StokesQ.fits", prefix + "StokesU.fits"
    output_i, output_i_mfs = prefix + "StokesI.fits", prefix + "StokesI_MFS.fits"

    # Collect the Q/U (and I) files of each channel
    pattern_q = re.compile(f"{re.escape(args.name_qu)}-(\\d+)-Q-image\\.fits")
    channels = []
    for filename in sorted(glob.glob(f"{args.name_qu}*.fits")):
        match_q = pattern_q.match(filename)
        if match_q:
            files = {'Q': filename, 'U': re.sub(r"-Q-image\.fits$", "-U-image.fits", filename)}
            if args.name_i:
                files['I'] = f"{args.name_i}-{match_q.group(1)}-image.fits"
                if not os.path.exists(files['I']):
                    print(f"Stokes I image {files['I']} not found (the Stokes I run needs the same -channels-out)")
                    sys.exit(1)
            ch = Channel(files, label=filename)
            if ch.is_all_nan():
                print(f"{filename}: All pixels are NaN, skipping this channel")
            else:
                channels.append(ch)

    if len(channels) == 0:
        print("No Q/U files found matching the pattern.")
        sys.exit(1)

    mfs_i = None
    if args.name_i:
        mfs_file = f"{args.name_i}-MFS-image.fits"
        if os.path.exists(mfs_file):
            mfs_i = Channel({'I': mfs_file}, label=mfs_file)
        else:
            print(f"Warning: {mfs_file} not found, no Stokes I MFS image written")

    # Flag beam outliers first, on the native beams, so that they cannot set the common resolution
    if args.flag_beam > 0:
        print("Flagging channels with beam major axis outliers...")
        beam_majors = [ch.beam[0] for ch in channels]
        mean_beam, std_beam = np.mean(beam_majors), np.std(beam_majors)
        threshold_beam = mean_beam + args.flag_beam * std_beam
        print(f"Flagging channels with beam major axis above {threshold_beam:.6e} (mean: {mean_beam:.6e}, std: {std_beam:.6e})")
        flagged_beam_indices = [i for i, b in enumerate(beam_majors) if b > threshold_beam]
        for i in flagged_beam_indices:
            print(f"Flagging channel {i} with beam major axis {beam_majors[i]:.6e}")
        plot_outlier_histogram(beam_majors, threshold_beam, 'Beam Major Axis Distribution',
                               'Major Axis Size (degrees)', 'beam_outliers.png')
        for i in reversed(flagged_beam_indices):
            channels.pop(i)

    if args.convolve:
        # smallest beam that contains the beams of all remaining channels (and of the Stokes I MFS image)
        beams = [ch.beam for ch in channels] + ([mfs_i.beam] if mfs_i is not None else [])
        common = Beams(major=[b[0] for b in beams]*u.deg, minor=[b[1] for b in beams]*u.deg,
                       pa=[b[2] for b in beams]*u.deg).common_beam()
        # pad by a 1.5-pixel Gaussian: otherwise the kernel for the beams that define the common beam is narrower
        # than a pixel, is badly sampled, and those channels are barely convolved (flux errors of tens of percent)
        pixscale = abs(channels[0].header['Q'].get('CDELT2', 0.0)) * u.deg
        common = common.convolve(Beam(major=1.5*pixscale, minor=1.5*pixscale, pa=0*u.deg))
        target_beam = (common.major.to(u.deg).value, common.minor.to(u.deg).value, common.pa.to(u.deg).value)
        print(f"Convolving channels to common resolution ({target_beam[0]*3600:.2f} x {target_beam[1]*3600:.2f} arcsec "
              f"@ {target_beam[2]:.1f} deg)")
        for channel in channels:
            channel.convolve_to_resolution(target_beam)
        if mfs_i is not None:
            mfs_i.convolve_to_resolution(target_beam)

    if args.noise_file or args.flag > 0:
        print("Estimating noise per channel...")
        noises = [ch.get_rms() for ch in channels]

        if args.flag > 0:
            mean_noise, std_noise = np.mean(noises), np.std(noises)
            threshold = mean_noise + args.flag * std_noise
            print(f"Flagging channels with noise above {threshold:.6e} (mean: {mean_noise:.6e}, std: {std_noise:.6e})")
            flagged_indices = [i for i, noise in enumerate(noises) if noise > threshold]
            for i in flagged_indices:
                print(f"Flagging channel {i} with noise {noises[i]:.6e}")
            plot_outlier_histogram(noises, threshold, 'Channel Noise Distribution', 'RMS Noise', 'noise_outliers.png')
            for i in reversed(flagged_indices):
                channels.pop(i)

    print("Creating cubes...")

    # Crop to the region file, if given
    if args.mask_reg:
        print(f"Applying mask from DS9 region file: {args.mask_reg}")
        wcs = WCS(channels[0].header['Q'], naxis=2)
        try:
            mask = parse_ds9_regions(args.mask_reg, wcs)
            print(f"Mask created with {np.sum(mask)} pixels selected out of {mask.size} total pixels")
            for channel in channels:
                channel.apply_mask(mask)
            if mfs_i is not None:
                mfs_i.apply_mask(mask)
        except Exception as e:
            print(f"Error processing region file: {e}")
            sys.exit(1)

    create_cube([channel.data['Q'] for channel in channels], output_q, channels[0].header['Q'])
    create_cube([channel.data['U'] for channel in channels], output_u, channels[0].header['U'])
    if args.name_i:
        create_cube([channel.data['I'] for channel in channels], output_i, channels[0].header['I'])
        if mfs_i is not None:
            fits.writeto(output_i_mfs, mfs_i.data['I'], header=mfs_i.header['I'], overwrite=True)
            print(f"Created Stokes I MFS image: {output_i_mfs}")

    if args.noise_file:
        print(f"Writing noise values to {args.noise_file}")
        noises = [ch.get_rms() for ch in channels]
        np.savetxt(args.noise_file, noises, delimiter="")

    if args.freq_file:
        print(f"Writing frequency list to {args.freq_file}")
        np.savetxt(args.freq_file, [ch.frequency for ch in channels], delimiter="")

    print("\nDone!")


if __name__ == "__main__":
    main()