from pathlib import Path
import tempfile
import unittest

from astropy.table import Table
import numpy as np

from heliolincrr.pointing_check import Night, field, annotate, COLUMNS


class PointingTests(unittest.TestCase):
    def setUp(self):
        self.files = [f'OBJ_MP_1234_r_{i:04d}_cat.fits.gz' for i in range(10)]
        d = np.array([[0,0],[6,1],[12,2],[3,15],[8,-6],[16,5],
                      [0,13],[13,-12],[8,8],[-5,8]], float)
        self.meta = np.array([[60000+i/1440, 359.999, 0, 500+x, 500+y,
                               1/3600, 0, 0, 1/3600] for i, (x,y) in enumerate(d)])
        self.values = np.column_stack((np.arange(10), 500-d,
                                       [359.999, 0]-2*d/3600,
                                       np.full(10, 17), np.zeros(10)))
        self.values[:, 3] %= 360
        self.rows = np.column_stack((np.arange(10), self.values))

    def evaluate(self, obs):
        return Night(self.files, self.meta, obs).evaluate(self.files[:3], self.values[:3])

    def test_holdout_and_wrap(self):
        result = self.evaluate(self.rows)
        self.assertEqual(result['status'], 'likely')
        self.assertEqual(result['extra'], 7)
        self.assertLess(result['pointing_arcsec'], .01)

    def test_short_arcs_and_confusion_are_not_strong(self):
        self.assertEqual(self.evaluate(self.rows[:3])['status'], 'possible')
        self.assertEqual(self.evaluate(np.vstack([self.rows]*2))['status'], 'possible')
        self.meta[:, 1] = np.nan
        self.assertEqual(self.evaluate(self.rows)['status'], 'insufficient')

    def test_linear_motion_coincident_with_drift(self):
        self.meta[:, 3:5] = 500+np.arange(10)[:, None]*[6,1]
        self.rows[:, 2:4] = 1000-self.meta[:, 3:5]
        self.rows[:, 4:6] = [359.999,0]-np.arange(10)[:,None]*[12,2]/3600
        self.assertNotEqual(self.evaluate(self.rows)['status'], 'likely')

    def test_mixed_fields_and_crowded_epochs(self):
        neighbors = self.rows.copy()
        neighbors[:, 2:4] = [550, 500]
        self.assertEqual(self.evaluate(np.vstack([self.rows, neighbors]))['status'], 'likely')
        self.files[0] = 'OBJ_MP_9999_0001_cat.fits.gz'
        self.assertEqual(self.evaluate(self.rows)['status'], 'mixed_fields')

    def test_missing_masks(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'full.fits'
            detail = Table(self.values[:3], names=COLUMNS)
            detail['trk_sub'] = ['id']*3
            detail['catalog_name'] = self.files[:3]
            detail.write(path)
            self.assertEqual(annotate(path, Path(tmp)/'missing')['id']['status'], 'missing_frames')
        self.assertEqual(field('OBJ_MP_1234_0040_cat.fits'), field(self.files[0]))
