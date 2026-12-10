"""L1/L2 naming conversions, independent of observing-program prefixes."""
from pathlib import Path

IMAGE_SUFFIXES = ('.fits.fz', '.fits.gz', '.fits')


def image_name(value):
    name=Path(str(value)).name
    return name.replace('_cat.fits.gz','.fits.gz').replace('_cat.fits','.fits')


def catalog_name(value):
    name=Path(str(value)).name
    if name.endswith(('_cat.fits','_cat.fits.gz')):return name
    if name.endswith('.fits.fz'):return name[:-8]+'_cat.fits'
    if name.endswith('.fits.gz'):return name[:-8]+'_cat.fits.gz'
    if name.endswith('.fits'):return name[:-5]+'_cat.fits'
    raise ValueError('Expected a FITS image name')


def catalog_path(root,night,value):
    folder=Path(root)/night/'L2'
    standard=folder/catalog_name(value)
    if standard.is_file():
        return standard
    direct=folder/Path(str(value)).name
    if direct.is_file():
        return direct
    alternate=folder/(standard.name.removesuffix('.gz') if standard.suffix == '.gz' else standard.name+'.gz')
    return alternate if alternate.is_file() else direct


def image_path(folder, value):
    """Resolve a catalog-derived exposure name to the actual L1 image."""
    folder = Path(folder)
    name = image_name(value)
    for suffix in IMAGE_SUFFIXES:
        if name.endswith(suffix):
            stem = name.removesuffix(suffix)
            break
    else:
        raise ValueError('Expected a FITS image name')
    for candidate in IMAGE_SUFFIXES:
        path = folder/(stem+candidate)
        if path.is_file():
            return path
    return folder/name
