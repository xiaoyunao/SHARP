"""Check the complete pre-GIF decision, including an empty surviving set."""
import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import unknown_morphology as engine
import package_unknown_review as package
import plot_unknown_links as plots
from unknown_review_gate import reviewable_rows
from heliolincrr import pointing_check


class RoutingTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.night = '20261223'
        self.paths = engine.paths_for(self.night, self.root)
        self.rows = [dict(linkage_id=i, trk_sub=f'TEST00{i}', n_obs=3,
                          image_names='a.fits.gz;b.fits.gz;c.fits.gz',
                          objids=f'{i};{i};{i}', mjds='61000;61000.01;61000.02')
                     for i in range(1, 4)]
        engine.atomic_json(self.paths['raw'], self.rows)

    def screen(self, statuses):
        def measurements(function, tasks, workers):
            return [dict(image_name=f, inputs=[], observations={
                str(i): ({'catalog_bad': False, '_pointing': [i, 1, 1, 1, 1, 17, 0]}
                         if function is engine.catalog_frame else {'psf_bad': None if i == 2 else False})
                for i in ids}) for _, _, f, ids in tasks]

        def diagnostics(groups, paths):
            if isinstance(statuses, Exception):
                raise statuses
            return {engine.row_hash(row): {'status': status}
                    for row, status in zip(self.rows, statuses)}

        with patch.object(engine, 'run_frames', measurements), \
                patch.object(pointing_check, 'evaluate_groups', diagnostics):
            return engine.screen_night(self.night, self.root, mask_dir=self.root/'masks')

    def test_screen_plot_and_legacy_read(self):
        report = self.screen(['likely', 'possible', 'no_signature'])
        self.assertEqual(report['counts'], {'pass': 1, 'review': 1, 'reject': 1})
        self.assertEqual(report['candidates'][0]['reason'], 'pointing_reverse_motion')
        self.assertNotIn('_pointing"', json.dumps(report))
        selected, _ = reviewable_rows(self.night, self.root, self.rows)
        self.assertEqual(selected, self.rows[1:])
        self.assertEqual(json.loads(self.paths['passed'].read_text()), self.rows[2:])
        _, meta = plots.parse_unknown_catalog(self.paths['raw'], self.root, self.night,
                                              0, set(), reviewable_only=True)
        self.assertEqual(set(meta), {'2', '3'})
        with self.assertRaises(ValueError):
            reviewable_rows(self.night, self.root, self.rows, strict=True)

    def test_degraded_check_preserves_earlier_decisions_and_retries(self):
        report = self.screen(OSError('unreadable'))
        self.assertEqual(report['counts'], {'pass': 2, 'review': 1, 'reject': 0})
        self.assertEqual(report['pointing_check']['counts'], {'unavailable': 3})
        report = self.screen(['possible', 'likely', 'insufficient'])
        self.assertEqual(report['counts'], {'pass': 2, 'review': 0, 'reject': 1})
        self.assertEqual(report['candidates'][1]['pre_pointing_status'], 'review')
        (self.root/'masks').mkdir()
        (self.root/'masks/new.fits.gz').touch()
        refreshed = self.screen(['possible']*3)
        self.assertEqual(refreshed['counts']['reject'], 0)

    def test_zero_survivors_does_not_recompute_at_packaging(self):
        self.screen(['likely']*3)
        args = package.build_argparser().parse_args([
            self.night, '--processed-root', str(self.root), '--root-out', str(self.root),
            '--out-root', str(self.root/'packages'), '--make-tar'])
        with patch.object(package, 'pointing_diagnostics', side_effect=AssertionError):
            result = package.build_package(args)
        manifest = json.loads(Path(result['manifest_json']).read_text())
        self.assertEqual(manifest['rows'], [])
        self.assertEqual(manifest['pointing_check']['counts'], {'likely': 3})
        with open(result['review_csv']) as stream:
            self.assertEqual(list(csv.reader(stream)), [['tracklet_id', 'is_real']])
