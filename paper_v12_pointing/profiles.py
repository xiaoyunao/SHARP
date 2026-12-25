"""Evaluate both pinned votes independently. One private checkpoint per exposure."""

import ctypes as c
import json, os, sys, tempfile, inspect, time, mmap, types
from contextlib import contextmanager
from multiprocessing import get_context
from pathlib import Path
import hashlib
import numpy as np
from astropy.io import fits
from astropy.table import Table
from heliolincrr import unknown_morphology as u
from inventory import base

lib = c.CDLL("libdeflate.so")
lib.libdeflate_alloc_decompressor.restype = c.c_void_p
lib.libdeflate_gzip_decompress.argtypes = [
    c.c_void_p,
    c.c_char_p,
    c.c_size_t,
    c.c_void_p,
    c.c_size_t,
    c.c_void_p,
]
lib.libdeflate_free_decompressor.argtypes = [c.c_void_p]


@contextmanager
def opened(path, **kwargs):
    if path.suffix != ".gz":
        with fits.open(path, **kwargs) as h:
            yield h
        return
    # Gzip checksum, trailer length and single member are checked by libdeflate.
    b = path.read_bytes()
    size = int.from_bytes(b[-4:], "little")
    assert 0 < size < 1100000000 and size % 2880 == 0
    with tempfile.NamedTemporaryFile(dir="/dev/shm") as tmp:
        tmp.truncate(size)
        with mmap.mmap(tmp.fileno(), size) as z:
            dc = lib.libdeflate_alloc_decompressor()
            try:
                rc = lib.libdeflate_gzip_decompress(
                    dc, b, len(b), c.addressof(c.c_char.from_buffer(z)), size, None
                )
                if rc:
                    raise ValueError("gzip status " + str(rc))
            finally:
                lib.libdeflate_free_decompressor(dc)
        del b
        with fits.open(tmp.name, memmap=True) as h:
            yield h


def limited_fit():
    # Discard pixels outside the objective before cubic interpolation, not after.
    src = inspect.getsource(u.fit_stamp)
    src = src.replace("(Y-dy)", "(Y[FIT_MASK]-dy)").replace(
        "(X-dx)", "(X[FIT_MASK]-dx)"
    )
    src = src.replace(
        "def fit(broad):",
        "data, error = data[FIT_MASK], error[FIT_MASK]\n    def fit(broad):",
    )
    src = src.replace("/error)[FIT_MASK]", "/error)")
    assert src.count("[FIT_MASK]") == 4
    ns = vars(u).copy()
    exec(src, ns)
    return ns["fit_stamp"]


def wrapped(func, table, fit):
    ns = dict(
        vars(u),
        Table=types.SimpleNamespace(read=lambda p: table),
        fits=types.SimpleNamespace(open=opened),
        fit_stamp=fit,
    )
    if os.getenv("STREAM_IMG"):
        from pixels import Rows, stream_image

        ns.update(
            fits=types.SimpleNamespace(open=stream_image),
            science_hdu=lambda h: h if isinstance(h, Rows) else u.science_hdu(h),
            image_pixels=lambda h: h if isinstance(h, Rows) else u.image_pixels(h),
        )
    return types.FunctionType(func.__code__, ns)


def scalar(x):
    if isinstance(x, np.generic):
        return x.item()
    raise TypeError(type(x))


def path(job):
    n, f, _ = job
    return Path("private/votes", n, f + ".json")


def both(job, validate=False):
    n, f, ids = job
    out = path(job)
    if not validate and out.exists():
        if json.loads(out.read_bytes())["ids"] == ids:
            return 0
    source = base(n)
    if n.startswith("2025") and os.getenv("MIRROR"):
        mirror = Path(os.environ["MIRROR"]) / "2025"
        if all(
            (mirror / n / level / name).exists()
            and (mirror / n / level / name).stat().st_size
            == (source / n / level / name).stat().st_size
            for level, name in [("L1", f.replace("_cat.fits", ".fits")), ("L2", f)]
        ):
            source = mirror
    args = (source, n, f.replace("_cat.fits", ".fits"), ids)
    l2 = u.catalog_path(*args[:3])
    stamp = u.signature(l2)
    tab = Table.read(l2)
    fit = limited_fit()
    a, b = [wrapped(fn, tab, fit)(args) for fn in (u.catalog_frame, u.psf_frame)]
    assert stamp == u.signature(l2)
    if validate:
        for fn, observed in [(u.catalog_frame, a), (u.psf_frame, b)]:
            truth = fn(args)
            for k, rec in truth["observations"].items():
                test = observed["observations"][k]
                assert rec.keys() == test.keys(), (k, rec, test)
                for name, value in rec.items():
                    if isinstance(value, float):
                        np.testing.assert_allclose(
                            test[name],
                            value,
                            rtol=1.0e-10,
                            atol=1.0e-10,
                            equal_nan=True,
                        )
                    else:
                        assert test[name] == value, (name, test[name], value)
        print("pinned match", n, f, len(ids))
    votes = {k: {**v, **b["observations"][k]} for k, v in a["observations"].items()}
    if all(
        v["psf_reason"].startswith(
            (
                "OSError",
                "TypeError",
                "AttributeError",
                "NameError",
                "ValueError: gzip",
                "ValueError: Cannot load",
            )
        )
        for v in votes.values()
        if "psf_reason" in v
    ) and all("psf_reason" in v for v in votes.values()):
        raise RuntimeError((n, f, next(iter(votes.values()))))
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".partial")
    tmp.write_text(
        json.dumps(dict(ids=ids, votes=votes, inputs=b["inputs"]), default=scalar)
    )
    tmp.replace(out)
    return len(ids)


if __name__ == "__main__":
    jobs = json.loads(Path("private/jobs.json").read_text())
    if sys.argv[1] == "test":
        print(len(jobs))
        for j in [
            next(a for a in jobs if 5 < len(a[2]) < 14),
            next(a for a in jobs if a[0].startswith("2025") and 4 < len(a[2]) < 10),
        ]:
            print(j, time.time())
            both(j, True)
        sys.exit()
    workers = int(sys.argv[1])
    part, parts = map(int, sys.argv[2:4])
    # The manifest stays fixed across retries. Shard before filtering checkpoints.
    jobs = [j for j in jobs if j[0].startswith("2025") == (part == -1)]
    if part >= 0:
        jobs = jobs[part::parts]
    jobs = [j for j in jobs if not path(j).exists()]
    print("start", len(jobs), workers)
    start = time.time()
    count = 0
    with get_context("fork").Pool(workers, maxtasksperchild=100) as pool:
        for i, n in enumerate(pool.imap_unordered(both, jobs), 1):
            count += n
            if i % 50 == 0 or i == len(jobs):
                print("done", i, count, round(time.time() - start, 1))
