"""Read the science image of a Schmidt L1 exposure."""
from astropy.io import fits


def science_hdu(hdus):
    for hdu in hdus:
        if (isinstance(hdu, (fits.PrimaryHDU, fits.ImageHDU, fits.CompImageHDU))
                and hdu.header.get('NAXIS') == 2
                and hdu.name.upper() not in {'FLG', 'BAD', 'MASK', 'DQ'}):
            return hdu
    raise ValueError('Missing 2-D L1 science image')


def image_pixels(hdu):
    """Use tile sections for fpack images and keep legacy FITS reads sequential."""
    return hdu.section if isinstance(hdu, fits.CompImageHDU) else hdu.data
