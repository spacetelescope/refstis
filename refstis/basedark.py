"""Functions to create a BaseDark for the STIS instrument

#. If not already done, perform bias subtraction
#. If after switch to side-2 electronics, perform temperature scaling
#. Join all imsets from input list into single file
#. combine and cr-reject
#. normalize to e/s by dividing by (exptime/gain)
#. Create and save a stability mask where 0 is unstable and 1 is stable for use in the weekdark DQ arrays with hot pixel information

.. note::

  * Side 1 operations ended on May 16, 2001.
  * Side 2 operations started on July 10, 2001.
  * The dark correction will only be applied to datasets after July 1, 2001 (MJD 52091.0).
"""


from astropy.io import fits
from astropy.stats import sigma_clipped_stats
import numpy as np
from scipy.ndimage import median_filter
import shutil
import argparse
import os

from . import functions
from .functions import SIDE2_MJD_START


def update_sci(filename):
    """Create the science extension of the baseline dark

    .. note:: The input file will be updated in-place.

    Parameters
    ----------
    filename: str
        name of the file to be updated
    """
    with fits.open(filename, mode='update') as hdu:
        im_mean, im_median, im_std = sigma_clipped_stats(hdu[('sci', 1)].data,
                                                         sigma=5,
                                                         maxiters=50)
        fivesig = im_mean + 5.0 * im_std
        only_hotpix = np.where(hdu[('sci', 1)].data >= fivesig,
                               hdu[('sci', 1)].data - im_mean,
                               0)

        # I don't see this being used
        med_im = median_filter(hdu[('sci', 1)].data, (3, 3))
        only_baseline = np.where(hdu[('sci', 1)].data >= fivesig,
                                 med_im,
                                 hdu[('sci', 1)].data)

        # Commenting out because the basedark isn't used to assign the DQ array.
        # hdu[('dq', 1)].data = np.where(only_hotpix >= .1,
        #                                16,
        #                                hdu[('dq', 1)].data)


# def find_hotpix(filename):
#     """Find hotpixels and update DQ array

#     Pixels hotter that median + 5*sigma will be updated to have a
#     DQ value of 16.

#     .. note:: The input file will be updated in-place.

#     Parameters
#     ----------

#     filename: str
#         filename of the input biasfile
#     """
#     with fits.open(filename, mode='update') as hdu:
#         im_mean, im_median, im_std = sigma_clipped_stats(hdu[('sci', 1)].data,
#                                                          sigma=3,
#                                                          maxiters=40)

#         five_sigma = im_median + 5 * im_std
#         index = np.where((hdu[('SCI', 1)].data > five_sigma) &
#                          (hdu[('SCI', 1)].data > im_mean + 0.1))

#         hdu[('DQ', 1)].data[index] = 16


def make_basedark(input_list, refdark_name='basedark.fits', bias_file=None,
                  dark_v_temp=0.07, s2ref_temp=18., anneal_number=None, hot_pix_thresh=0.1, stability_file=None):
    """Make a monthly baseline dark from the input list.

    Parameters
    ----------
    input_list: list
        list of input dark files

    refdark_name: str
        name of the output reference file

    bias_file: str or None
        bias file to be used in calibration (optional)

    dark_v_temp : float, default=0.07
        slope of temperature correction for side-2 (1/°C)

    s2ref_temp : float, default=18.
        reference temperature for side-2 (°C)
    
    anneal_number : int
        anneal number, used for plotting and filenames related to the stability mask

    hot_pix_thresh : float
        threshold for identifying hot pixels in counts/s. Used to set the F-ratio threshold. Default is 0.1 cts/s.

    stability_file : str, optional
        name of the output stability mask, needed by make_weekdark.  Defaults to
        anneal_<anneal_number>_stability_mask.fits in the same directory as refdark_name.

    """
    print('#-------------------------------#')
    print('#        Running basedark       #')
    print('#-------------------------------#')
    print(f'output to: {refdark_name}')
    print(f'with biasfile {bias_file}')

    # bias subtract data if not already done
    if bias_file:
        flt_list = [functions.bias_subtract_data(item, bias_file) for item in input_list]
    else:
        flt_list = input_list

    cr_masks = functions.get_stability_cr_masks(flt_list) # Get the CRs in the basedark stack for use in the stability mask
    for filename in flt_list:
        texpstrt = fits.getval(filename, 'texpstrt', 0)
        if texpstrt >= SIDE2_MJD_START:
            functions.apply_dark_correction(filename, texpstrt,
                                            dark_v_temp=dark_v_temp, s2ref_temp=s2ref_temp)


    joined_filename = refdark_name.replace('.fits', '_joined.fits')
    crj_filename = joined_filename.replace('.fits', '_crj.fits')

    # if not bias_file:
    #     raise IOError('No biasfile specified, this task needs one to run')

    print('Joining images')
    functions.msjoin(flt_list, joined_filename)

    print('Performing CRREJECT')
    crdone = functions.bd_crreject(joined_filename)
    if not crdone:
        functions.bd_calstis(joined_filename, bias_file)

    functions.normalize_crj(crj_filename)
    shutil.copy(crj_filename, refdark_name)

    update_sci(refdark_name)

    functions.update_header_from_input(refdark_name, input_list,
                                       dark_v_temp=dark_v_temp, s2ref_temp=s2ref_temp)
    fits.setval(refdark_name, 'TASKNAME', ext=0, value='BASEDARK')

    print('Cleaning...')
    functions.RemoveIfThere(crj_filename)
    functions.RemoveIfThere(joined_filename)
    # map(functions.RemoveIfThere, flt_list)

    print('Making an unstable pixel mask...')
    if stability_file is None:
        label = 'stability_mask.fits' if anneal_number is None else f'anneal_{anneal_number}_stability_mask.fits'
        stability_file = os.path.join(os.path.dirname(refdark_name), label)
    stability_file = functions.get_unstable_pixels(flt_list, cr_masks, anneal_number, hot_pix_thresh=hot_pix_thresh, stability_filename=stability_file, plot=True)
    print(f'Unstable pixel mask done for {stability_file}')

    print('basedark done for {}'.format(refdark_name))


def call_make_basedark():
    """Parse command line arguments and call ``make_basedark``.
    """
    parser = argparse.ArgumentParser()

    parser.add_argument('input_list',
                        metavar='FILE',
                        nargs='*',
                        help='input files to turn into reference file')

    parser.add_argument('-o',
                        dest='refdark_name',
                        metavar='OUTNAME',
                        type=str,
                        default='basebias.fits',
                        help='output name for the reference file; default="basebias.fits"')

    parser.add_argument('-b',
                        dest='bias_file',
                        metavar='BIASNAME',
                        type=str,
                        default=None,
                        help='bias file for calibration; default=None')

    parser.add_argument('-s',
                        dest='dark_v_temp',
                        type=float,
                        default=0.07,
                        help='slope of temperature correction for side-2; default=0.07 / °C')

    parser.add_argument('-r',
                        dest='s2ref_temp',
                        type=float,
                        default=18.,
                        help='reference temperature for side-2; default=18 °C')
    
    parser.add_argument('-a',
                        dest='anneal_number',
                        type=int,
                        default=None,
                        help='anneal number for the basedark period; default=None')

    parser.add_argument('-t',
                        dest='hot_pix_thresh',
                        type=float,
                        default=0.1,
                        help='threshold for classifying hot pixels in counts/s; default=0.1 cts/s')

    parser.add_argument('-m',
                        dest='stability_file',
                        metavar='MASKNAME',
                        type=str,
                        default=None,
                        help='output name for the stability mask; default="anneal_<number>_stability_mask.fits"')

    kwargs = vars(parser.parse_args())
    make_basedark(**kwargs)
