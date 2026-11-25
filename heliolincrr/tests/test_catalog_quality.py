"""Pixel quality flags must be honored even when the extraction flag is zero."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from astropy.table import Table, MaskedColumn

from heliolincrr.catalog_quality import clean_flags
from heliolincrr.mask_gaia import prefilter_l2
from heliolincrr.make_tracklet_linreproj import read_l2_catalog
from heliolincrr import unknown_morphology as morphology


class CatalogQualityTests(unittest.TestCase):
    def test_each_flag_and_missing_value_is_rejected(self):
        tab = Table(dict(Flag=[0, 1, 0, 0, 0, 0],
                         Flag_ISO=[0, 0, 32, 0, np.nan, 0],
                         Flag_ISO_Num=[0, 0, 0, 1, 0, 0]))
        tab["Flag_ISO_Num"] = MaskedColumn(tab["Flag_ISO_Num"], mask=[0, 0, 0, 0, 0, 1])
        self.assertEqual(clean_flags(tab).tolist(), [True, False, False, False, False, False])
        self.assertEqual(len(prefilter_l2(tab)), 1)
        self.assertEqual(len(prefilter_l2(tab, require_flag0=False)), 6)
        self.assertEqual(clean_flags(Table(dict(Flag=[0, 1]))).tolist(), [True, False])

    def test_linker_also_rejects_flags_from_old_masked_catalogues(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "catalog.fits"
            Table(dict(objID=[1, 2], MJD=[61368., 61368.], RA_Win=[10., 11.],
                       DEC_Win=[0., 0.], Flag=[0, 0], Flag_ISO=[0, 32],
                       Flag_ISO_Num=[0, 5])).write(path)
            self.assertEqual(list(read_l2_catalog(path)["objID"]), [1])

    def test_single_flagged_detection_rejects_whole_link_before_psf(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            night = "20261124"
            row = dict(linkage_id=1, n_obs=3, image_names="a.fits;b.fits;c.fits",
                       objids="1;2;3", mjds="61368;61368.01;61368.02")
            morphology.atomic_json(morphology.paths_for(night, root)["raw"], [row])

            def measured_frames(function, tasks, workers):
                if not tasks:
                    return []
                self.assertIs(function, morphology.catalog_frame)
                return [
                    dict(image_name=name, inputs=[], observations={
                        oid: dict(catalog_bad=False, quality_bad=name == "b.fits") for oid in ids})
                    for _, _, name, ids in tasks
                ]

            with patch.object(morphology, "run_frames", side_effect=measured_frames):
                report = morphology.screen_night(night, root)
            self.assertEqual(report["counts"], {"pass": 0, "reject": 1, "review": 0})
            self.assertEqual(report["candidates"][0]["reason"], "invalid_detection_flags")
            self.assertEqual(report["n_psf_frames"], 0)
