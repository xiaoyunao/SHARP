"""Regression checks for skipped-frame linking and Gaia candidate vetoes."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astropy.time import Time

from heliolincrr import gaia_candidate_gate, unknown_morphology
from heliolincrr.make_tracklet_linreproj import exposure_pairs
from heliolincrr.run_linear_links_from_tracklets import (
    build_edges, enumerate_maximal_paths, prepare_tracklet_rows,
)


class UnknownCadenceTests(unittest.TestCase):
    def test_rolling_pairs_start_at_each_exposure(self):
        names = ['OBJ_TJNL5_0001_r_0001_cat.fits'] * 34
        epochs = [61300 + m / 1440 for m in range(34)]
        pairs = exposure_pairs(names, epochs, 10, 60, "rolling")
        self.assertEqual(pairs, [(i, i + 11) for i in range(23)])
        self.assertEqual({i for pair in pairs for i in pair}, set(range(34)))
        self.assertTrue({(0, 11), (11, 22), (1, 12), (12, 23)} <= set(pairs))

    def test_rolling_uses_elapsed_time_and_preserves_sequence_pairs(self):
        names = ['OBJ_YSO_ORI_g_0001_cat.fits'] * 7
        epochs = [61300 + m / 1440 for m in [0, 1, 10, 11, 12, 22, 23]]
        pairs = exposure_pairs(names, epochs, 10, 60, "rolling")
        self.assertEqual(pairs, [(0, 3), (1, 4), (2, 5), (3, 5), (4, 6)])
        self.assertTrue(set(exposure_pairs(names, epochs, 10, 60)) <= set(pairs))

    def test_rolling_respects_maximum_gap_and_mp_adjacency(self):
        names = ['OBJ_YSO_ORI_r_0001_cat.fits'] * 6
        epochs = [61300 + m / 1440 for m in [0, 1, 2, 62, 63, 64]]
        self.assertEqual(exposure_pairs(names, epochs, 10, 60, "rolling"), [(2, 3)])
        names = ['OBJ_MP_f', 'OBJ_MP_g', 'OBJ_YSO_f', 'OBJ_MP_h', 'OBJ_YSO_g']
        epochs = [61300 + m / 1440 for m in [0, 1, 2, 3, 20]]
        self.assertEqual(exposure_pairs(names, epochs, 10, 60, "rolling"), [(0, 1), (2, 4)])

    def test_independent_rolling_tracklets_link_through_their_endpoints(self):
        names = [f'OBJ_YSO_ORI_r_{i:04d}_cat.fits' for i in range(34)]
        epochs = [61300 + m / 1440 for m in range(34)]
        pairs = exposure_pairs(names, epochs, 10, 60, "rolling")
        table = Table(rows=[(str(k), 10 + i / 3600, 0., 10 + j / 3600, 0.,
                             epochs[i], epochs[j], names[i], names[j], 1, 1)
                            for k, (i, j) in enumerate(pairs)],
                      names=['tracklet_id', 'ra1', 'dec1', 'ra2', 'dec2', 'mjd1', 'mjd2',
                             'file1', 'file2', 'objID1', 'objID2'])
        rows = prepare_tracklet_rows(table)
        outgoing, incoming, _ = build_edges(rows, 5, 10, require_shared_endpoint=True)
        paths = enumerate_maximal_paths(rows, outgoing, incoming)
        self.assertEqual(len(rows), 23)
        self.assertEqual(len(paths), 11)
        self.assertEqual({i for path in paths for i in path}, set(range(len(pairs))))
        self.assertIn([pairs.index(pair) for pair in [(0, 11), (11, 22), (22, 33)]], paths)
        self.assertIn([pairs.index(pair) for pair in [(1, 12), (12, 23)]], paths)

    def test_non_mp_selects_first_beyond_ten_minutes(self):
        names = ['OBJ_TJNL5_0001_r_0001_cat.fits'] * 7
        minutes = [0, 1, 10, 11, 12, 22, 23]
        epochs = [61300 + m / 1440 for m in minutes]
        self.assertEqual(exposure_pairs(names, epochs, 10), [(0, 3), (3, 5)])
        self.assertEqual(exposure_pairs(names, epochs, 0), [(i, i + 1) for i in range(6)])

    def test_mp_preserves_adjacent_pairs_in_a_mixed_group(self):
        names = ['OBJ_MP_f', 'OBJ_MP_g', 'OBJ_YSO_f', 'OBJ_MP_h', 'OBJ_YSO_g']
        epochs = [61300 + m / 1440 for m in [0, 1, 2, 3, 20]]
        self.assertEqual(exposure_pairs(names, epochs, 10, 60), [(0, 1), (2, 4)])

    def test_non_mp_includes_sixty_minutes_and_restarts_after_a_long_gap(self):
        names = ['OBJ_TJNL5_0001_r_0001_cat.fits'] * 9
        epochs = [61300 + m / 1440 for m in [0, 10, 11, 71, 132, 140, 143, 204, 215]]
        self.assertEqual(exposure_pairs(names, epochs, 10, 60), [(0, 2), (2, 3), (4, 6), (7, 8)])
        self.assertEqual(exposure_pairs(names, epochs, 10), [(0, 2), (2, 3), (3, 4), (4, 6), (6, 7), (7, 8)])

    def test_mp_keeps_long_adjacent_pair(self):
        names = ['OBJ_MP_f', 'OBJ_MP_g']
        self.assertEqual(exposure_pairs(names, [61300, 61300 + 180/1440], 10, 60), [(0, 1)])


class GaiaCandidateTests(unittest.TestCase):
    def test_tile_matching_uses_proper_motion_and_keeps_all_close_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            tile = Path(tmp) / 'tile.fits'
            Table({
                'source_id': [10, 11, 12], 'ra': [10.0, 10.0 + 10 / 3600, 10.0 + 16 / 3600],
                'dec': [0., 0., 0.], 'pmra': [1000., 0., 0.], 'pmdec': [0., 0., 0.],
            }).write(tile)
            positions = SkyCoord([10 + 10 / 3600, 10 + 14 / 3600] * u.deg, [0, 0] * u.deg)
            epochs = Time([2026., 2026.], format='decimalyear', scale='utc')
            hits = gaia_candidate_gate.match_tile(tile, positions, positions.cartesian.xyz.value.T, epochs)
            self.assertEqual(hits, [{10, 11}, {12}])

    def test_veto_counts_distinct_frames_and_keeps_legacy_report_readable(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            night = '20261123'
            paths = unknown_morphology.paths_for(night, root)
            names = ['a.fits', 'b.fits', 'c.fits']
            candidates = [
                dict(linkage_id=i, n_obs=3, image_names=';'.join(names), objids=f'{i};{i};{i}',
                     mjds='61300;61300.01;61300.02', ras_deg='10;10;10', decs_deg='0;0;0')
                for i in (1, 2)
            ]
            unknown_morphology.atomic_json(paths['raw'], candidates)
            gaia = {(n, i): ({42, 43} if i == 1 and n in names[:2] else {100 + j})
                    for i in (1, 2) for j, n in enumerate(names)}

            def measurements(func, tasks, workers):
                key = 'psf_bad' if func is unknown_morphology.psf_frame else 'catalog_bad'
                for _, _, name, ids in tasks:
                    self.assertEqual(ids, [2])
                    yield {'image_name': name, 'observations': {2: {key: False}}, 'inputs': []}

            with (
                patch.object(gaia_candidate_gate, 'match_detections', return_value=(gaia, [])),
                patch.object(unknown_morphology, 'run_frames', side_effect=measurements),
            ):
                report = unknown_morphology.screen_night(night, root, gaia_dir=root)
            self.assertEqual(report['counts'], {'pass': 1, 'reject': 1, 'review': 0})
            self.assertEqual(report['candidates'][0]['gaia_repeated_source_ids'], [42, 43])
            self.assertEqual(report['candidates'][0]['psf_vote'], 'not_attempted')
            self.assertEqual(unknown_morphology.read_current_report(night, root), report)
            report.pop('gaia')
            report['engine_sha256'] = unknown_morphology.PRE_GAIA_ENGINE_SHA256
            unknown_morphology.atomic_json(paths['report'], report)
            self.assertEqual(unknown_morphology.read_current_report(night, root), report)
