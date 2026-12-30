from astropy.io import fits as pyfits
from astropy.stats import sigma_clipped_stats
import numpy as np
import os
import stat
import shutil
from scipy.ndimage import median_filter
from astropy.time import Time
import datetime
from mpl_toolkits.axes_grid1 import make_axes_locatable
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.ticker import ScalarFormatter

from stistools.calstis import calstis
from stistools.ocrreject import ocrreject
from stistools.basic2d import basic2d


SIDE2_MJD_START = 52091.  # July 1, 2001


def update_header_from_input(filename, input_list, dark_v_temp=0.07, s2ref_temp=18., stability_file=None, hot_pix_thresh=0.1):
    """Updates header of output file using keywords from the input data

    If a header keyword is not consistent in this step, an error will be
    raised.

    Note that `dark_v_temp`, `s2ref_temp`, `stability_file`, and `hot_pix_thresh` are only used for dark files.
    """
    targname = get_keyword(input_list, 'TARGNAME', 0)
    if targname == 'BIAS':
        filetype = 'CCD BIAS IMAGE'
    elif targname == 'DARK':
        filetype = 'DARK IMAGE'
    else:
        raise ValueError(f'targname {targname} not understood')

    gain = get_keyword(input_list, 'CCDGAIN', 0)
    if gain == 1:
        frequency = 'Weekly'
        N_period = 4
    elif gain == 4:
        frequency = 'Bi-Weekly'
        N_period = 2
    else:
        raise ValueError(f'Frequency {frequency} not understood')

    nimsets = count_imsets(input_list)

    proposals = list(set([pyfits.getval(item, 'PROPOSID') for item in input_list]))
    prop_titles = list(set([pyfits.getval(item, 'PROPTTL1') for item in input_list]))

    data_start_pedigree, data_end_pedigree, data_start_mjd, data_end_mjd = get_start_and_endtimes(input_list)
    # anneal_weeks = divide_anneal_month(data_start_mjd, data_end_mjd, '/grp/hst/stis/calibration/anneals/', N_period)
    # useafter = 'value'
    # for begin, end in anneal_weeks:
    #     if (begin < data_start_mjd) and (end > data_end_mjd):
    #         begin_time = Time(begin, format = 'mjd', scale = 'utc').iso  #anneal week start
    #         useafter = datetime.datetime.strptime(begin_time.split('.')[0], '%Y-%m-%d %H:%M:%S').strftime('%b %d %Y %X')

    month, day, time, year = Time(data_start_mjd, format='mjd').datetime.ctime().split()[1:]
    useafter = '{:s} {:02d} {:s} {:s}'.format(month, int(day), year, time)

    hdu_out = pyfits.HDUList(pyfits.PrimaryHDU())
    hdu_out[0].header['FILENAME'] = os.path.split(filename)[1]
    hdu_out[0].header['NEXTEND'] = 3
    hdu_out[0].header['TELESCOP'] = 'HST'
    hdu_out[0].header['INSTRUME'] = 'STIS'
    hdu_out[0].header['DETECTOR'] = ('CCD', 'detector in use: CCD')

    if targname == 'BIAS':
        hdu_out[0].header['CCDAMP'] = get_keyword(input_list, 'CCDAMP', 0)
        hdu_out[0].header['CCDGAIN'] = gain
        hdu_out[0].header['CCDOFFST'] = get_keyword(input_list, 'CCDOFFST', 0)
    elif targname == 'DARK':
        hdu_out[0].header['CCDAMP'] = 'ANY'
        hdu_out[0].header['CCDGAIN'] = -1
        hdu_out[0].header['CCDOFFST'] = -1
    else:
        raise ValueError('{} for targname not understood'.format(targname))

    hdu_out[0].header['OPT_ELEM'] = 'ANY'
    hdu_out[0].header['APERTURE'] = 'ANY'
    hdu_out[0].header['OBSTYPE'] = 'ANY'
    hdu_out[0].header['BINAXIS1'] = get_keyword(input_list, 'BINAXIS1', 0)
    hdu_out[0].header['BINAXIS2'] = get_keyword(input_list, 'BINAXIS2', 0)
    hdu_out[0].header['FILETYPE'] = filetype
    hdu_out[0].header['PEDIGREE'] = f'INFLIGHT {data_start_pedigree} {data_end_pedigree}'
    hdu_out[0].header['USEAFTER'] = useafter
    hdu_out[0].header['DESCRIP'] = f"{frequency} gain={gain} {targname.lower()} for STIS CCD data taken after {useafter[:11]}"
    while len(hdu_out[0].header['DESCRIP']) < 67:
        hdu_out[0].header['DESCRIP'] = hdu_out[0].header['DESCRIP'] + '-'
    if len(hdu_out[0].header['DESCRIP']) > 67:
        raise ValueError('DESCRIP is too long! {}'.format(hdu_out[0].header['DESCRIP']))

    hdu_out[0].header.add_comment(f'Reference file created by {__name__}')

    hdu_out[0].header.add_history('Super{} image, combination of {} input {} frames taken in'.format(targname.lower(),
                                                                                                     nimsets,
                                                                                                     targname.lower()))
    hdu_out[0].header.add_history('CCDGAIN={}, BINAXIS1={}, BINAXIS2={} mode.'.format(hdu_out[0].header['CCDGAIN'],
                                                                                      hdu_out[0].header['BINAXIS1'],
                                                                                      hdu_out[0].header['BINAXIS2']))

    hdu_out[0].header.add_history('All input frames were from Proposal(s) {}:'.format('/'.join(map(str, proposals))))
    for item in prop_titles:
        hdu_out[0].header.add_history(item)

    hdu_out[0].header.add_history('The following input files were used:')
    for item in input_list:
        hdu_out[0].header.add_history(os.path.split(item)[1])
    hdu_out[0].header.add_history('')

    if targname == 'BIAS':
        hdu_out[0].header.add_history('The data were split into sub-lists of less than 30 ')
        hdu_out[0].header.add_history('imsets each. The script "refbias" was run on the')
        hdu_out[0].header.add_history('individual sub-lists and then averaged using the script')
        hdu_out[0].header.add_history('"refaver". The "refbias" procedure works as follows.')
        hdu_out[0].header.add_history('After joining the files together into a multi-imset')
        hdu_out[0].header.add_history('file, overscan subtraction is performed for every')
        hdu_out[0].header.add_history('individual bias frame. The bias frames in the multi-')
        hdu_out[0].header.add_history('imset file are then combined using ocrreject, which')
        hdu_out[0].header.add_history('performs a three-step iterative cosmic-ray rejection')
        hdu_out[0].header.add_history('with rejection thresholds of 5, 4, and 3 sigma,')
        hdu_out[0].header.add_history('respectively.')
        hdu_out[0].header.add_history('')
        hdu_out[0].header.add_history('After cosmic ray rejection, the combined bias was')
        hdu_out[0].header.add_history('divided by the number of frames combined (ocrreject')
        hdu_out[0].header.add_history('adds images instead of averaging them), using the ')
        hdu_out[0].header.add_history('stsdas.toolbox.imgtools.mstools.msarith routine.')
        hdu_out[0].header.add_history('Subsequently, hot pixels (and columns) were identified ')
        hdu_out[0].header.add_history('as follows. A median-filtered version of the averaged ')
        hdu_out[0].header.add_history('bias is created (kernel = 15 x 3 pixels) and')
        hdu_out[0].header.add_history('subtracted from the averaged bias, leaving a')
        hdu_out[0].header.add_history('"residual" image containing hot pixels and columns.')
        hdu_out[0].header.add_history('The pixels hotter than 5 sigma of the effective RMS')
        hdu_out[0].header.add_history('noise in the residual bias image are then identified,')
        hdu_out[0].header.add_history('and flagged as such in the Data Quality (DQ)')
        hdu_out[0].header.add_history('extension of the output reference bias file.')

    elif targname == 'DARK':
        if data_start_mjd >= SIDE2_MJD_START:
            hdu_out[0].header['REF_TEMP'] = s2ref_temp
            hdu_out[0].header['DRK_VS_T'] = dark_v_temp
        else:
            hdu_out[0].header['REF_TEMP'] = (None, 'side-1 electronics')
            hdu_out[0].header['DRK_VS_T'] = (None, 'side-1 electronics')

        hdu_out[0].header.add_history('This superdark image is a combination of 2 images.')
        hdu_out[0].header.add_history('The first is a "baseline dark" image which is a  ')
        hdu_out[0].header.add_history('(typically) monthly average of (cosmic-ray-rejected)')
        hdu_out[0].header.add_history('dark files. The second image is made locally within the')
        hdu_out[0].header.add_history('"weekdark" script.')
        hdu_out[0].header.add_history('These gain {} darks are'.format(hdu_out[0].header['CCDGAIN']))
        if data_start_mjd >= SIDE2_MJD_START:
            hdu_out[0].header.add_history('first corrected for temperature (C) using the factor')
            hdu_out[0].header.add_history('1.0 / (1.0 + DRK_V_TMP * (OCCDHTAV - S2_REF_TEMP)) and then')
        hdu_out[0].header.add_history('combined together (cosmic rays are rejected in the')
        hdu_out[0].header.add_history('combination) using calstis,')
        hdu_out[0].header.add_history('and normalized to a dark time of 1 second. After that,')
        hdu_out[0].header.add_history('hot pixels in that normalized dark are updated into the ')
        hdu_out[0].header.add_history('baseline dark. These hot pixels have a value higher than ')
        hdu_out[0].header.add_history('(baseline dark current + 5 sigma of the new dark).')
        hdu_out[0].header.add_history('Previously hot pixels that have fully annealed out ')
        hdu_out[0].header.add_history('between the observing dates of the baseline and the')
        hdu_out[0].header.add_history('new dark are being assigned a value equal to that in')
        hdu_out[0].header.add_history('a median-filtered (kernel = 5x5 pixels) version of')
        hdu_out[0].header.add_history('the baseline dark.')
        if stability_file:
            with pyfits.open(stability_file) as mask:
                f_thresh = mask[0].header['FTHRESH']
            hdu_out[0].header.add_history(f'The pixels hotter than {hot_pix_thresh:g} electron/sec in this dark')
            hdu_out[0].header.add_history('are being assigned a DQ value of 16 if their dark current')
            hdu_out[0].header.add_history('was unstable over the anneal period, or 32 if it was stable.')
            hdu_out[0].header.add_history('Here DQ=32 does not mean a large blemish.')
            hdu_out[0].header.add_history(f'Unstable means an F-ratio above {f_thresh:g}')
            hdu_out[0].header.add_history('For a pixel over the anneal period, (see WFC3 ISR 2018-15).')

    with pyfits.open(filename) as ref:
        hdu_out.append(pyfits.ImageHDU(data=ref[1].data))
        hdu_out[1].header['EXTNAME'] = 'SCI'
        hdu_out[1].header['EXTVER'] = 1
        hdu_out[1].header['PCOUNT'] = 0
        hdu_out[1].header['GROUNT'] = 1

        hdu_out.append(pyfits.ImageHDU(data=ref[2].data))
        hdu_out[2].header['EXTNAME'] = 'ERR'
        hdu_out[2].header['EXTVER'] = 1
        hdu_out[2].header['PCOUNT'] = 0
        hdu_out[2].header['GROUNT'] = 1

        hdu_out.append(pyfits.ImageHDU(data=ref[3].data))
        hdu_out[3].header['EXTNAME'] = 'DQ'
        hdu_out[3].header['EXTVER'] = 1
        hdu_out[3].header['PCOUNT'] = 0
        hdu_out[3].header['GROUNT'] = 1

    hdu_out.writeto(filename, overwrite=True, output_verify='exception')


def get_start_and_endtimes(input_list):
    times = []
    for ifile in input_list:
        times.append(pyfits.getval(ifile, 'texpstrt', 0))
        times.append(pyfits.getval(ifile, 'texpend', 0))
    times.sort()
    start_mjd = times[0]
    end_mjd = times[-1]
    times = np.array([x.split()[0] for x in Time(times, format='mjd', scale='utc').iso])

    start_list = times[0].split('-')
    end_list = times[-1].split('-')

    # return strings in format mm/dd/yyyy
    start_str = f'{start_list[2]}/{start_list[1]}/{start_list[0]}'
    end_str = f'{end_list[2]}/{end_list[1]}/{end_list[0]}'
    return start_str, end_str, start_mjd, end_mjd


def make_resicols_image(residual_image, yfrac=1):
    print("Making residual column image")

    ystart = 0
    yend = min(1024, int(np.floor(yfrac * residual_image.shape[0] + .5)))

    residual_columns = np.mean(residual_image[ystart:yend], axis=0)
    print(ystart, '-->', yend)
    residual_columns_image = residual_columns * np.ones(residual_image.shape[1])[:, np.newaxis]

    return residual_columns_image


def make_residual(mean_bias, kern=(3, 15)):
    """Create residual image

    Median filter the median with a 15 x 3 box and subtract from the mean
    to produce the residual image.
    """
    mean_hdu = pyfits.open(mean_bias)
    mean_image = mean_hdu[('sci', 1)].data

    median_image = median_filter(mean_image, kern)

    medi_mean = sigma_clipped_stats(median_image, sigma=3, maxiters=40)[0]
    mean_mean = sigma_clipped_stats(mean_image, sigma=3, maxiters=40)[0]
    diffmean = mean_mean - medi_mean

    median_image += diffmean
    residual_image = mean_image - median_image

    return residual_image, median_image


def normalize_crj(filename):
    """Normalize the input filename by exptime / gain and flush hdu
    """
    with pyfits.open(filename, mode='update') as hdu:
        exptime = hdu[0].header['TEXPTIME']
        gain = hdu[0].header['ATODGAIN']

        norm_factor = float(exptime) / gain
        print('Normalizing by ', norm_factor)
        hdu[('sci', 1)].data /= norm_factor
        hdu[('err', 1)].data /= abs(norm_factor)

        hdu[0].header['TEXPTIME'] = 1


def msjoin(imset_list, out_name='joined_out.fits'):
    """ Replicate msjoin functionality in pure python
    """
    hdu = pyfits.open(imset_list[0])

    ext_count = 0
    n_offset = len(hdu[1:]) // 3 + 1
    for dataset in imset_list[1:]:
        add_hdu = pyfits.open(dataset)
        for extension in add_hdu[1:]:
            extension.header['EXTVER'] = ext_count // 3 + n_offset
            hdu.append(extension)
            ext_count += 1

    hdu[0].header['NEXTEND'] = len(hdu) - 1
    hdu.writeto(out_name, output_verify='exception', overwrite=True)

    if not os.path.exists(out_name):
        raise IOError('Error in refstis:functions:msjoin() -- output file not written!')


def crreject(input_file, workdir=None):
    if 'oref' not in os.environ:
        os.environ['oref'] = '/grp/hst/cdbs/oref/'

    path, name = os.path.split(input_file)
    name, ext = os.path.splitext(name)
    trailerfile = os.path.join(path, name + '_crreject_log.txt')

    output_blev = input_file.replace('.fits', '_blev.fits')
    output_crj = input_file.replace('.fits', '_crj.fits')

    with pyfits.open(input_file) as hdu:
        nimset = hdu[0].header['nextend'] / 3
        nrptexp = hdu[0].header['nrptexp']
        crcorr = hdu[0].header['crcorr']
        blevcorr = hdu[0].header['blevcorr']

    if nimset <= 1 and crcorr != "COMPLETE":
        print("Sorry, your input image seems to have only 1 imset, but it isn't cr-rejected.")
        print("This task can only handle 'raw' or 'flt images with the NEXTEND keyword equal to 3*N (N > 1).")
        print("Bye now... better luck next time!")
        raise ValueError('nimset <=1 and CRCORR not complete')

    if crcorr != "COMPLETE":
        if (nrptexp != nimset):
            pyfits.setval(input_file, 'NRPTEXP', value=nimset)
            pyfits.setval(input_file, 'CRSPLIT', value=1)

        pyfits.setval(input_file, 'CRCORR', value='PERFORM')
        # pyfits.setval(input_file, 'DQICORR', value='PERFORM')
        pyfits.setval(input_file, 'APERTURE', value='50CCD')
        pyfits.setval(input_file, 'APER_FOV', value='50x50')
        if blevcorr != 'COMPLETE':
            print('Performing BLEVCORR')
            pyfits.setval(input_file, 'BLEVCORR', value='PERFORM')
            status = basic2d(input_file,
                             output_blev,
                             outblev='',
                             dqicorr='perform',
                             blevcorr='perform',
                             doppcorr='omit',
                             lorscorr='omit',
                             glincorr='omit',
                             lflgcorr='omit',
                             biascorr='omit',
                             darkcorr='omit',
                             flatcorr='omit',
                             photcorr='omit',
                             statflag=False,
                             verbose=False,
                             trailer=trailerfile)
            if status != 0:
                try:
                    print()
                    with open(trailerfile) as tr:
                        for line in tr.readlines():
                            print('    {}'.format(line.strip()))
                finally:
                    raise Exception(f'BASIC2D failed to properly reduce {input_file}')
        else:
            print('Blevcorr already Performed')
            shutil.copy(input_file, output_blev)

        print('Performing OCRREJECT')
        status = ocrreject(input=output_blev,
                           output=output_crj,
                           verbose=False,
                           trailer=trailerfile)
        if status != 0:
            try:
                print()
                with open(trailerfile) as tr:
                    for line in tr.readlines():
                        print('    {}'.format(line.strip()))
            finally:
                raise Exception('OCRREJECT failed to properly reduce {}'.format(output_blev))

    elif (crcorr == "COMPLETE"):
        print("CR rejection already done")
        os.rename(input_file, output_crj)

    pyfits.setval(output_crj, 'FILENAME', value=output_crj)

    with pyfits.open(output_crj) as hdu:
        gain = hdu[0].header['atodgain']
        ccdgain = hdu[0].header['ccdgain']
        xsize = hdu[1].header['naxis1']
        ysize = hdu[1].header['naxis2']
        xbin = hdu[0].header['binaxis1']
        ybin = hdu[0].header['binaxis2']

        try:
            ncombine = hdu[0].header['ncombine']
        except KeyError:
            ncombine = hdu[1].header['ncombine']

    print(f'Number of combined imsets is {ncombine} while number of imsets is {nimset}')
    print(f'Dividing cosmic-ray-rejected image by {ncombine}...')
    out_div = output_crj.replace('.fits', '_div.fits')

    # this used to be a call to MSARITH, is anything else needed?
    # modifying the error too (done), etc?
    hdu = pyfits.open(output_crj)
    hdu[('sci', 1)].data /= ncombine
    hdu[('err', 1)].data /= ncombine
    hdu.writeto(out_div, output_verify='exception', overwrite=True)

    os.remove(output_blev)
    os.remove(output_crj)

    return out_div


def count_imsets(file_list):
    """Count the total number of imsets in a file list.

    The total number of imsets is counted by dividing the total number
    of extensions (NEXTEND) by 3 (SCI, ERR, DQ).

    Parameters
    ----------
    file_list : list
        list of all files to be counted

    Returns
    -------
    total : int
        number of imsets
    """
    if not isinstance(file_list, list):
        file_list = [file_list]

    total = 0
    for item in file_list:
        total += pyfits.getval(item, 'NEXTEND', ext=0) / 3

    return total


def get_keyword(file_list, keyword, ext=0):
    """Return the value from a header keyword over a list of files.

    if the value is not consistent accross the input files, an assertion error
    will be raised
    """
    kw_set = set([pyfits.getval(item, keyword, ext=ext) for item in file_list])
    assert len(kw_set) == 1, f'multiple values found for kw: {keyword}'

    return list(kw_set)[0]


def bd_crreject(joinedfile):
    """Check if cosmic-ray rejection has been performed on input file

    if cosmic-ray rejection has already been done on the input bias image,
    skip all calstis-related calibration steps
    """
    print(joinedfile)

    fd = pyfits.open(joinedfile)
    nimset = fd[0].header['nextend'] / 3
    nrptexp = fd[0].header['nrptexp']
    crcorr = fd[0].header['crcorr']
    crdone = 0

    if (crcorr == "COMPLETE"):
        crdone = 1
        print('OK, CR rejection already done')
        os.rename(joinedfile, joinedfile.replace('_joined', '_crj'))
    else:
        print(f'crcorr found = {crcorr}')

    if nimset <= 1 and not crdone:
        print("Sorry, your input image seems to have only 1 imset, but it isn't cr-rejected.")
        print("This task can only handle 'raw' or 'flt images with the NEXTEND keyword equal to 3*N (N > 1).")
        print("Bye now... better luck next time!")
        raise ValueError('Something bad happened')

    if not crdone:
        print('FYI: CR rejection not already done')
        print(('Keyword NRPTEXP = ' + str(nrptexp) + ' while nr. of imsets = ' + str(nimset)))
        if (nrptexp != nimset):
            pyfits.setval(joinedfile, 'NRPTEXP', value=nimset)
            pyfits.setval(joinedfile, 'CRSPLIT', value=1)

            print(f'>>>> Updated keyword NRPTEXP to {nimset}')
            print('     (and set keyword CRSPLIT to 1)')
            print(f'     in {joinedfile}')

    return crdone


def bd_calstis(joinedfile, thebiasfile=None):
    """Run CalSTIS on the joined file.

    Header keywords will be set for ocrreject to work correctly and not
    flag regions outside the original aperture:
    APERTURE --> 50CCD
    APER_FOV --> '50x50'
    DARKCORR --> 'OMIT'
    FLATCORR --> 'OMIT'

    Parameters
    ----------
    joinedfile : str
        join of multiple input darks
    thebiasfile : str, bool
        the biasfile to be subtracted by basic2d
    """
    with pyfits.open(joinedfile, 'update') as hdu:
        hdu[0].header['CRCORR'] = 'PERFORM'
        hdu[0].header['APERTURE'] = '50CCD'
        hdu[0].header['APER_FOV'] = '50x50'
        hdu[0].header['DARKCORR'] = 'OMIT'
        hdu[0].header['FLATCORR'] = 'OMIT'

        if thebiasfile:
            hdu[0].header['BIASFILE'] = thebiasfile

    crj_file = joinedfile.replace('.fits', '_crj.fits')

    path, name = os.path.split(joinedfile)
    name, ext = os.path.splitext(name)
    trailerfile = os.path.join(path, name + '_bd_calstis_log.txt')

    if os.path.exists(crj_file):
        print(f'Deleting old file: {crj_file}')
        os.remove(crj_file)

    if os.path.exists(trailerfile):
        print(f'Deleting old file: {trailerfile}')
        os.remove(trailerfile)

    print(f'Running CalSTIS on {joinedfile}')
    print(f'to create: {crj_file}')
    status = calstis(joinedfile,
                     wavecal="",
                     outroot="",
                     savetmp=False,
                     verbose=False,
                     trailer=trailerfile)
    if status != 0:
        try:
            print()
            with open(trailerfile) as tr:
                for line in tr.readlines():
                    print(f'    {line.strip()}')
        finally:
            raise Exception(f'CalSTIS failed to properly reduce {joinedfile}')

    pyfits.setval(crj_file, 'FILENAME', value=os.path.split(crj_file)[1])


def RemoveIfThere(item):
    """Remove a file only if it already exists

    Parameters
    ----------
    item : str
        file to be removed

    Examples
    --------
    >>> RemoveIfThere('/path/to/file.txt')
    """
    if os.path.exists(item):
        os.remove(item)


def refaver(reffiles, combined_name):
    """Average two reference files together using itools msarith.

    Parameters
    ----------
    reffiles : list
        List of reference files to be averaged together
    combined_name : str
        Output name of the combined file
    """
    from .msarith import msarith

    print('#-----------------------#')
    print('combining datasets')
    print(reffiles)
    print('into')
    print(combined_name)
    print('#-----------------------#')

    all_paths = {os.path.split(item)[0] for item in reffiles}
    assert len(all_paths) == 1, "More than one path found"

    initial_dir = os.getcwd()
    if list(all_paths)[0] != '':
        os.chdir(list(all_paths)[0])

    all_subfiles = []
    for subfile in reffiles:
        subfile = os.path.split(subfile)[-1]
        outfile = subfile.replace('.fits', '_aver.fits')
        print("Running (itools) msarith / 2 on {}".format(subfile))
        msarith(subfile, '/', 2, outfile, verbose=True)
        all_subfiles.append(outfile)

    assert len(all_subfiles) == 2, 'Length of subfiles doesnt equal 2: {}'.format(all_subfiles)

    if not combined_name.endswith('.fits'):
        combined_name = combined_name + '.fits'

    # remove path from output name
    combined_name = os.path.split(combined_name)[-1]

    msarith(all_subfiles[0], '+', all_subfiles[1], combined_name, verbose=True)

    for filename in all_subfiles:
        os.remove(filename)

    # move back to beginning location
    os.chdir(initial_dir)


def apply_dark_correction(filename, expstart, dark_v_temp=0.07, s2ref_temp=18.):
    """Perform temperature scaling to input dark file

    All science extensions in the input filename will be scaled to the reference
    temperatue of s2ref_temp °C.

    Parameters
    ----------
    filename : str
        full path to input FITS file
    expstart : str
        start time in MJD of the dataset
    dark_v_temp : float, default=0.07
        slope of temperature correction for side-2 (1/°C)
    s2ref_temp : float, default=18.
        reference temperature for side-2 (°C)
    """
    with pyfits.open(filename, mode='update') as ofile:
        if 'tempcorr' not in ofile[0].header:
            nextend = ofile[0].header['nextend']

            for ext in np.arange(1, nextend, 3):
                occdhtav = ofile[ext].header['OCCDHTAV']
                factor = 1.0 / (1.0 + dark_v_temp * (float(occdhtav) - s2ref_temp))
                ofile[ext].data = ofile[ext].data * factor
                print(f'{filename}, ext {ext}: Scaling data by {factor:.6f} for temperature: {occdhtav}')
                ofile[ext + 1].data = np.sqrt((ofile[ext + 1].data)**2 * (factor**2))  # Modify the error array
                ofile[ext].header.add_history(
                    f'File scaled for Side-2 temperature uncertainty by data * (1.0 + {dark_v_temp} * ({occdhtav} - {s2ref_temp})) following description is STIS TIR 2004-01')

            ofile[0].header['tempcorr'] = 'COMPLETE'
        else:
            print(f"TEMPCORR = {ofile[0].header['tempcorr']}, no temperature correction applied to {filename}")


def bias_subtract_data(filename, biasfile, outdir=''):
    """Perform bias subtraction on input dataset

    basic2d from calstis will be run on the input dataset with the
    steps DQICORR, BLEVCORR, and BIASCORR set to perform.

    Parameters
    ----------
    filename : str
        full path to input FITS file
    biasfile : str
        full path to the bias FITS file to be subtracted
    outdir : str, optional
        if specified, the directory to send the bias-subtracted output file

    Returns
    -------
    filename : str
        full_path to the bias subtracted file
    """
    with pyfits.open(filename) as hdu:
        if (hdu[0].header['BLEVCORR'] == 'COMPLETE') or (hdu[0].header['BIASCORR'] == 'COMPLETE'):
            print("BIAS correction already done for {}".format(filename))
            return filename

        # Did we run the pixel-based CTE correction on the input file?
        # If so, this changes the extension of the output file.
        cte_corrected = hdu[0].header.get('PCTECORR', 'OMIT').strip() == 'COMPLETE'

    path, name = os.path.split(filename)
    name, ext = os.path.splitext(name)
    if outdir:
        path = outdir
    trailerfile = os.path.join(path, name + '_bias_subtract_log.txt')

    biasfile = make_path_safe(biasfile)

    output_filename = name.rsplit('_raw', 1)[0] + ('_flc' if cte_corrected else '_flt') + '.fits'
    output_filename = os.path.join(path, output_filename)
    if os.access(output_filename, os.F_OK | os.W_OK):
        os.remove(output_filename)

    # Check to see if input directory allows write access.  Copy data to output directory if not.
    if (not os.access(filename, os.W_OK)) and (os.path.dirname(filename) != os.path.dirname(output_filename)):
        shutil.copy(filename, os.path.dirname(output_filename))
        filename = os.path.join(os.path.dirname(output_filename), os.path.basename(filename))
        # Inherit destination directory read/write permissions (not execute) + user write:
        all_read_write = stat.S_IRUSR | stat.S_IWUSR | stat.S_IRGRP | stat.S_IWGRP | stat.S_IROTH | stat.S_IWOTH
        os.chmod(filename, (os.stat(os.path.dirname(filename)).st_mode | stat.S_IWUSR) & all_read_write)
    elif not os.access(filename, os.W_OK):
        raise IOError('Directory with input data does not allow write access. ' +
                      f'Please specify an explicit outdir.  {filename}')

    pyfits.setval(filename, 'BIASFILE', ext=0, value=biasfile, comment='')
    status = basic2d(filename,
                     output=output_filename,
                     dqicorr='perform',
                     blevcorr='perform',
                     biascorr='perform',
                     doppcorr='omit',
                     lorscorr='omit',
                     glincorr='omit',
                     lflgcorr='omit',
                     darkcorr='omit',
                     flatcorr='omit',
                     photcorr='omit',
                     verbose=False,
                     trailer=trailerfile)
    if status != 0:
        try:
            print()
            with open(trailerfile) as tr:
                for line in tr.readlines():
                    print('    {}'.format(line.strip()))
        finally:
            raise Exception(f'BASIC2D failed to properly reduce {filename}')

    return output_filename


def make_path_safe(filename):
    """Make a full path to file safe for use in FITS headers.

    For full paths that are less than 67 characters, the filename is simply
    returned.  When the full path is equal to or greater than 67, then the path
    is inserted into the environment as 'refdir' and the filename is returned as
    'refdir$filename'.  This will prevent the filename from being split accross
    multiple FITS keywords, and is a convention understood by many
    tasks/pipelines.

    Parameters
    ----------
    filename : str
        Full path + name to the file.

    Returns
    -------
    filename : str
        Safe filename that can fit in a single FITS keyword.

    Examples
    --------
    >>> make_path_safe('/short/path/reference_file.fits')
    /short/path/reference_file.fits

    >>> make_path_safe('/really/really/really/really/really/really/really/really/reference_file.fits')
    refdir$reference_file.fits
    """
    if len(filename) < 67:
        return filename

    path, filename = os.path.split(filename)
    # calstis wants the '/' at the end
    if not path.endswith('/'):
        path += '/'

    os.environ['refdir'] = path

    filename = 'refdir$' + filename

    return filename

def get_unstable_pixels(flt_list, cr_masks, anneal_number, hot_pix_thresh, stability_filename, plot):
    """Find unstable pixels across a set of dqicorr/blevcorr/biascorr/temp scaled darks 

    Follows the WFC3/UVIS code by Matthew Bourque/ Jennifer Medina, the ACS/WFC code by Dave Borncamp, 
    and the stis-pixhist code by Doug Branton outlined in WFC3 ISR 2018-15 and ACS ISR 2017-05

    Parameters
    ----------
    flt_list : list
        list of input dark files over a basedark period
    cr_masks : dict
        boolean cosmic ray mask for each filename in flt_list
    anneal_number : int
        anneal number for the basedark period
    hot_pix_thresh : float
        threshold for identifying hot pixels in counts/s
    stability_filename : str
        name of the output file with 0s where unstable 1s where stable.
    plot : bool
        option to make diagnostic plots

    Returns
    -------
    filename : str
        full_path to the bias subtracted file
    """
    if stability_filename is None:
        label = 'stability_mask.fits' if anneal_number is None else f'anneal_{anneal_number}_stability_mask.fits'
        stability_filename = os.path.join(os.path.dirname(flt_list[0]), label)
    stability_filename = os.path.abspath(stability_filename)

    # STEP 1: Get the dark exposure time for each flt and assert that they're are the same
    dark_exptimes = [pyfits.getval(filename, 'TEXPTIME', 0) for filename in flt_list]
    assert all(exptime == dark_exptimes[0] for exptime in dark_exptimes), "All input darks must have the same exposure time"
    dark_exptime = dark_exptimes[0]

    # STEP 2: Replace specific DQ values with NaNs since we don't want them throwing off the F-ratio. From WFC3 ISR 2018-15:
    # pixels that are flagged in the DQ arrays, i.e. bad detector pixels (flag=4), saturated pixels (flag=256), 
    # pixels with bad flat values (flag=512), sink pixels (flag=1024), and cosmic rays (flag=8192), 
    # are set to a NaN value so that they are ignored during future analysis.

    for filename in flt_list:
        # copy all the flt files to a new _cleaned.fits so we don't overwrite the original flts
        path, name = os.path.split(filename)
        name, ext = os.path.splitext(name)
        cleaned_flts = os.path.join(path, name + '_cleaned.fits')
        shutil.copy(filename, cleaned_flts)
        with pyfits.open(cleaned_flts, mode = 'update') as hdul:
            data_array = hdul[1].data
            err_array = hdul[2].data
            dq_array = hdul[3].data
            
            bad_flags = 4 | 256 | 512 | 1024
            bad_mask = ((dq_array & bad_flags) != 0) | cr_masks[filename]
            data_array[bad_mask] = np.nan
            err_array[bad_mask] = np.nan

            # Re-assign the datas array with the NaNs
            hdul[1].data = data_array
            hdul[2].data = err_array

    flt_list_cleaned = [os.path.join(os.path.split(f)[0], os.path.splitext(os.path.split(f)[1])[0] + '_cleaned.fits') for f in flt_list]
    
    # STEP 3: Get the F Ratio. On ACS and WFC3 they make an hd5f file for with each column as the Y axis and each dark as the X. 
    # Here we can just make data cubes for SCI, ERR, DQs (a bit slower but works)
    sci_arrays = [] 
    err_arrays = []
    for f in flt_list_cleaned:
        with pyfits.open(f) as hdul:
            sci_arrays.append(hdul[1].data)
            err_arrays.append(hdul[2].data)
    # data cubes for numpy: 0 axis is time, 1 axis is detector Y, 2 axis is detector X (so shape is N_darksx1024x1024)
    sci_cube = np.stack(sci_arrays)
    err_cube = np.stack(err_arrays)

    # Per-pixel stats over the anneal
    sci_mean = np.nanmean(sci_cube, axis=0)
    sci_var  = np.nanvar(sci_cube, axis=0)
    err_var  = np.nanmean(err_cube**2, axis=0)

    # F ratio (WFC3 ISR 2018-15 Eq. 1 / findf.py multi_read line 88)
    f_image = (sci_var - err_var) / sci_mean + 1

    # STEP 4: Find a suitable F Ratio threshold using f_image, sci_mean
    stability_threshold = get_stability_threshold(f_image=f_image, sci_mean=sci_mean, hot_pix_thresh=(hot_pix_thresh*dark_exptime), dark_exptime=dark_exptime, anneal_number=anneal_number, plot=plot, plot_dir=os.path.dirname(stability_filename))
    
    # STEP 5: Apply this threshold to the f_image and get a pixel stability mask 
    stability_mask = np.where(f_image > stability_threshold, False, True)

    # STEP 6: Save this as a FITS file for use in the weekdarks in the same anneal
    hdu = pyfits.PrimaryHDU(stability_mask.astype(np.uint8))
    hdu.header['ANNEAL'] = (anneal_number, 'Anneal period number')
    hdu.header['FTHRESH'] = (float(stability_threshold), 'F-ratio stability threshold')
    hdu.header['HOTTHRSH'] = (float((hot_pix_thresh*dark_exptime)), 'Hot pixel threshold [counts]')
    hdu.header['NDARKS'] = (len(flt_list), f'Number of {dark_exptime}s darks used')
    hdu.header['DATE'] = (datetime.datetime.now().isoformat(timespec='seconds'), 'Creation date')
    hdu.header['COMMENT'] = '1 = stable pixel, 0 = unstable'
    hdu.writeto(stability_filename, overwrite=True)

    # STEP 7: Clean up the intermediate files
    for f in flt_list_cleaned:
        os.remove(f)

    return stability_filename

def get_stability_cr_masks(flt_list):
    """Find the cosmic rays in a set of dqicorr/blevcorr/biascorr darks

    This has to run before the darks are tempscaled since ocrreject uses the READNSE and ATODGAIN headers which tempscale doesn't update

    Parameters
    ----------
    flt_list : list
        list of BIASCORR input dark files over a basedark period

    Returns
    -------
    cr_masks : dict
        boolean cosmic ray mask (Trues where 8192) for each flt
    """
    for filename in flt_list:
        with pyfits.open(filename, mode='update') as hdul:
            if 'tempcorr' in hdul[0].header:
                raise ValueError(f'{filename} is already temperature scaled, cosmic rays need to be found before that')
            hdul[('dq', 1)].data &= ~8192  # Remove any existing DQ=8192 flags (probably shouldn't be any there to begin with...)

    # Find actual cosmic rays with parameters CRSIGMAS=40,39,38, CRRADIUS=2.5, and CRTHRESH=0 (different than bd_crreject and based on the WFC3 ISR suggested parameters):
    input_flts = ', '.join(flt_list) # ocrreject needs it in this format
    path, name = os.path.split(flt_list[0])
    name, ext = os.path.splitext(name)
    trailerfile = os.path.join(path, name + '_anneal_ocrreject_log.txt')
    output_file = os.path.join(path, name + '_anneal_crj.fits')
    if os.access(output_file, os.F_OK | os.W_OK):
        os.remove(output_file)
    # CR reject them (2 pixel grow square around each) but CRRADIUS is a bit counter-inutive, based on how I understood "Rejection Propagation to Neighboring Pixels" from STIS ISR 1998-11
    # CRRADIUS=2.5 should be a square centered on the CR pixel with length 5 pixels, which is kind of what WFC3 does: 
    # "To ensure that the wings of the cosmic rays are completely flagged, we “grow” (i.e. expand) the cosmic ray masks in the DQ arrays of the * blv tmp.fits by a radius of 2 pixels"
    status = ocrreject(input_flts, output_file, crsigmas='40,39,38', crradius=2.5, crthresh=0, trailer=trailerfile)
    if status != 0:
        try:
            print()
            with open(trailerfile) as tr:
                for line in tr.readlines():
                    print('    {}'.format(line.strip()))
        finally:
            raise Exception(f"OCRREJECT failed to combine the darks in this anneal for unstable pixel flagging")

    # Save the cosmic ray pixels, then clear them from the flts so the superdark gets the same input as before
    cr_masks = {}
    for filename in flt_list:
        with pyfits.open(filename, mode='update') as hdul:
            dq = hdul[('dq', 1)].data
            cr_masks[filename] = (dq & 8192) != 0
            dq &= ~8192

    return cr_masks

def get_stability_threshold(f_image, sci_mean, hot_pix_thresh, dark_exptime, anneal_number, plot, plot_dir='.'):
    """Take an F-ratio and mean counts image over an anneal and recreate WFC3's method of finding a stability threshold.
    
    Parameters
    ----------
    f_image : 2d array
        Pixel stability metric over the anneal
    sci_mean : 2d array
        Mean counts of each pixel over the anneal
    hot_pix_thresh : float
        Value in counts (NOT COUNTS/S!) to consider as hot
    anneal_number : int
        Anneal number, only used in plotting
    plot : bool
        Make a sci_mean vs f_image plot
    plot_dir : str
        Directory to save the stability plots

    Returns
    -------
    stability_threshold : float
        F-ratio that changes the population of cold stable pixels by < 0.5%
    """

    # Code adopted from WFC3's pixhist.uvis.utils.get_stability_threshold(scimean, fratio, postflash)

    # The fratio's that we will iterate through in order to determine the
    # correct f threshold for this anneal.
    f_thresholds = np.arange(1.0, 15.0, 0.1)
    detector_size = sci_mean.shape[0] * sci_mean.shape[1]

    # Determine curve of unstable/stable percentages
    hot_unstables = []
    hot_stables = []
    cold_unstables = []
    cold_stables = []
    for f_threshold in f_thresholds:
        hot_unstable = np.where((sci_mean > hot_pix_thresh) & (f_image > f_threshold))
        hot_unstables.append((hot_unstable[0].size / detector_size) * 100.)
        
        hot_stable = np.where((sci_mean > hot_pix_thresh) & (f_image <= f_threshold))
        hot_stables.append((hot_stable[0].size / detector_size) * 100.)
        
        cold_unstable = np.where((sci_mean <= hot_pix_thresh) & (f_image > f_threshold))
        cold_unstables.append((cold_unstable[0].size / detector_size) * 100.)
        
        cold_stable = np.where((sci_mean <= hot_pix_thresh) & (f_image <= f_threshold))
        cold_stables.append((cold_stable[0].size / detector_size) * 100.)

    # Determine ideal stability threshold
    index = 0
    for i in range(len(cold_stables)):
        diff = cold_stables[i] - cold_stables[i-1]
        if diff > 0 and diff <= 0.05:
            index = i
            break
    stability_threshold = round(float(f_thresholds[index]), 2)
    
    in_range = (f_image > 1e-4) & (f_image < 1e4) & (sci_mean > 1e-2) & (sci_mean < 1e5) # Check if there's anything to plot for the F-image (for the CI tests really)
    if plot and not np.any(in_range):
        print('No F-ratios in the plotted range, so skipping the stability plots')
        plot = False
    if plot:
        # Adapted code from Doug's notebook to recreate the figures from WFC3/ ACS ISRS 
        fig = plt.figure(figsize=(10, 10), dpi=200)
        plt.style.use('seaborn-v0_8-darkgrid')
        ax = fig.add_subplot(111)
        divider = make_axes_locatable(ax)
        cax = divider.append_axes('right', size='5%', pad=0.2)
        x_space = np.logspace(np.log10(0.01), np.log10(100000.0), 100)
        y_space = np.logspace(np.log10(0.0001), np.log10(10000.0), 100)
        im = ax.hist2d(np.ravel(sci_mean), np.ravel(np.array(f_image)), bins=(x_space, y_space), cmap='hot', norm=colors.LogNorm())
        
        ax.grid(True)
        ax.set_yscale("log")
        ax.set_xscale("log")
        ax.axvline(hot_pix_thresh, color='g', label=f"Hot Pixel Threshold ({hot_pix_thresh/dark_exptime} cts/s)", lw=2)
        ax.axhline(stability_threshold, color='b', label=f'Stability Threshold (F={stability_threshold})', lw=3)
        if anneal_number is not None:
            ax.set_title(f"Anneal {anneal_number} Pixel Stability vs Mean Science")
        else:
            ax.set_title("Anneal Pixel Stability vs Mean Science")
        ax.set_ylabel("Pixel Stability (fratio)")
        ax.set_xlabel("Mean SCI Value (Electrons)")
        plt.colorbar(im[3], cax=cax)
        ax.legend()
        if anneal_number is not None:
            plt.savefig(os.path.join(plot_dir, f'anneal_{anneal_number}_stability.png'), dpi=300, bbox_inches='tight')
        else:
            plt.savefig(os.path.join(plot_dir, 'stability.png'), dpi=300, bbox_inches='tight')
        plt.close(fig)

        # Adapted code from Doug's notebook to get a stability threshold plot like Fig 4 of WFC3 ISR 2018-15 
        fig, ax = plt.subplots(figsize=(12, 8))

        ax.stackplot(f_thresholds, hot_unstables, cold_unstables, hot_stables, cold_stables,
                    labels=["Hot + Unstable", "Cold + Unstable",  "Hot + Stable", "Cold + Stable"],
                    colors=["red", 'blue', 'orange', 'green'],
                    alpha=0.6)
        ax.set_xlim(1,15)
        ax.set_ylim(10**-1.5,10**2)
        ax.set_yscale("log")
        ax.set_ylabel("Number of pixels (% of Detector)")
        ax.set_xlabel("Stability Ratio")
        ax.axvline(stability_threshold, color='darkred', lw=2, ls='--', label=f'Stability Threshold (F={stability_threshold})')
        if anneal_number is not None:
            ax.set_title(f"Anneal {anneal_number} Pixel Stability Thresholds")
        else:
            ax.set_title("Anneal Pixel Stability Thresholds")
        plt.axis()
        ax.legend(loc='upper right', frameon=True, fontsize=12)
        ax.get_yaxis().set_major_formatter(ScalarFormatter())
        ax.set_yticks([1,2,5,10,50,100])
        ax.grid(True, which='major', linestyle='--', linewidth=0.5, color='gray', alpha=0.7)
        if anneal_number is not None:
            plt.savefig(os.path.join(plot_dir, f'anneal_{anneal_number}_thresholds.png'), dpi=300, bbox_inches='tight')
        else:
            plt.savefig(os.path.join(plot_dir, 'thresholds.png'), dpi=300, bbox_inches='tight')
        plt.close(fig)

    return stability_threshold