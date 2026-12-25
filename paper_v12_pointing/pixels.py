"""Read the exact non-scaled IMG plane on demand. Never read display cutouts."""

import gzip
import os
from contextlib import contextmanager
import numpy as np
from astropy.io import fits


def header(stream):
    raw = bytearray()
    for block in range(100):
        b = stream.read(2880)
        if len(b) != 2880:
            raise ValueError("incomplete FITS header")
        raw.extend(b)
        if any(b[i : i + 8] == b"END     " for i in range(0, 2880, 80)):
            return fits.Header.fromstring(bytes(raw))
    raise ValueError("unrecognized header size")


class Rows:
    def __init__(self, stream, meta):
        self.stream = stream
        self.header = meta
        self.shape = (meta["NAXIS2"], meta["NAXIS1"])
        self.plane = np.empty(self.shape, dtype=">f4")
        self.end = 0

    def __getitem__(self, slices):
        stop = slices[0].stop
        assert 0 < stop <= self.shape[0]
        if stop > self.end:
            # Decompress each row at most once. Only complete stamps enter the fit.
            for lo in range(self.end, stop, 128):
                buf = memoryview(self.plane[lo : min(stop, lo + 128)]).cast("B")
                if self.stream.readinto(buf) != len(buf):
                    raise OSError("Incomplete L1 scan")
            self.end = stop
        return self.plane[slices]


@contextmanager
def stream_image(path, **kwargs):
    if path.suffix == ".gz":
        with gzip.open(path, "rb") as stream:
            primary = header(stream)
            if primary["NAXIS"] == 0:
                meta = header(stream)
                if (
                    meta.get("XTENSION") == "IMAGE"
                    and meta.get("EXTNAME", "").upper() == "IMG"
                    and meta["NAXIS"] == 2
                    and meta["BITPIX"] == -32
                    and meta.get("BSCALE", 1) == 1
                    and meta.get("BZERO", 0) == 0
                    and "BLANK" not in meta
                ):
                    q = Rows(stream, meta)
                    yield q
                    if os.getenv("IO_AUDIT"):
                        print(
                            "L1 bytes",
                            stream.fileobj.tell(),
                            path.stat().st_size,
                            q.end,
                        )
                    return
    with fits.open(path, **kwargs) as hdus:
        yield hdus
