from datetime import datetime, timedelta
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from astropy.io import fits

from targeted_observing.server_common import TZ, load_config, runtime, write_json
from targeted_observing.server_l2_watch import readiness, recent_nights
from targeted_observing import server_service as service


NIGHT = '20261118'
OPEN = datetime(2026, 11, 19, 5, 5, tzinfo=TZ)
DEADLINE = OPEN.replace(hour=9, minute=0)


class L2WatchTests(unittest.TestCase):
    def inputs(self, folder):
        c = load_config()
        c.update(base=str(Path(folder)/'base'), processed_root=str(Path(folder)/'processed'),
                 raw_root=str(Path(folder)/'raw'))
        revision = Path(folder)/'revision'
        write_json(revision/'plan.json', dict(end_local='2026-11-19T05:00:00+08:00'))
        write_json(runtime(c)/'published'/f'{NIGHT}.json', dict(revision=str(revision)))
        raw = Path(c['raw_root'])/NIGHT/'OBJ'
        l2 = Path(c['processed_root'])/NIGHT/'L2'
        raw.mkdir(parents=True)
        l2.mkdir(parents=True)
        self.raw(raw/'OBJ_TJNL5_0001_r_0001.fits', '2026-11-18T20:55:00')
        return c, raw, l2

    def raw(self, path, exposure_end):
        fits.PrimaryHDU(header=fits.Header({'EXPEND': exposure_end})).writeto(path)

    def poll(self, c, now):
        value = readiness(NIGHT,c,now)
        write_json(runtime(c)/'l2_watch'/f'{NIGHT}.json',value)
        return value

    def test_first_window_begins_five_minutes_after_plan_end(self):
        with tempfile.TemporaryDirectory() as folder:
            c,raw,l2 = self.inputs(folder)
            self.assertEqual(self.poll(c,OPEN-timedelta(seconds=1))['status'],'waiting_for_observing_end')
            self.assertEqual(self.poll(c,OPEN)['status'],'waiting_for_raw_quiet')
            self.assertEqual(self.poll(c,OPEN+timedelta(minutes=4, seconds=59))['status'],'waiting_for_raw_quiet')
            self.assertEqual(self.poll(c,OPEN+timedelta(minutes=5))['status'],'waiting_for_last_l2')

    def test_arriving_raw_restarts_window_even_while_waiting_for_l2(self):
        with tempfile.TemporaryDirectory() as folder:
            c,raw,l2 = self.inputs(folder)
            self.poll(c,OPEN)
            self.poll(c,OPEN+timedelta(minutes=5))
            filename = 'OBJ_OtherProgram_g_0002.fits'
            self.raw(raw/filename,'2026-11-18T21:00:00')
            (l2/'OBJ_OtherProgram_g_0002_cat.fits.gz').write_bytes(b'catalog')
            reset=self.poll(c,OPEN+timedelta(minutes=6))
            self.assertEqual(reset['status'],'waiting_for_raw_quiet')
            self.assertEqual(reset['raw_quiet_since'],(OPEN+timedelta(minutes=6)).isoformat())
            self.assertFalse(self.poll(c,OPEN+timedelta(minutes=10))['ready'])
            result=self.poll(c,OPEN+timedelta(minutes=11))
            self.assertEqual(result['last_raw'],filename)
            self.assertEqual(result['trigger'],'last_exposure_l2')

    def test_exposure_time_picks_last_frame_and_earlier_missing_l2_does_not_block(self):
        with tempfile.TemporaryDirectory() as folder:
            c,raw,l2 = self.inputs(folder)
            # Last to arrive by file timestamp, but first by actual exposure.
            self.raw(raw/'OBJ_EP_r_0002.fits','2026-11-18T20:50:00')
            for name in ('test_0003.fits','OBJ_start.fits','OBJ_focus_0004.fits','engineering_0005.fits'):
                self.raw(raw/name,'2026-11-18T23:50:00')
            (l2/'OBJ_TJNL5_0001_r_0001_cat.fits').write_bytes(b'catalog')
            self.poll(c,OPEN)
            result=self.poll(c,OPEN+timedelta(minutes=5))
            self.assertEqual(result['raw_files'],2)
            self.assertEqual(result['last_raw'],'OBJ_TJNL5_0001_r_0001.fits')
            self.assertEqual(result['trigger'],'last_exposure_l2')

    def test_nine_am_releases_with_no_l2_but_cannot_bypass_raw_window(self):
        with tempfile.TemporaryDirectory() as folder:
            c,raw,l2 = self.inputs(folder)
            self.poll(c,DEADLINE-timedelta(minutes=5))
            self.assertEqual(self.poll(c,DEADLINE-timedelta(minutes=1))['status'],'waiting_for_raw_quiet')
            self.assertEqual(self.poll(c,DEADLINE)['trigger'],'morning_deadline')
            self.raw(raw/'OBJ_MP_0001_r_0002.fits','2026-11-19T01:00:00')
            self.assertFalse(self.poll(c,DEADLINE+timedelta(minutes=1))['ready'])
            self.assertEqual(self.poll(c,DEADLINE+timedelta(minutes=6))['trigger'],'morning_deadline')

    def test_without_plan_wait_until_nine_then_observe_raw(self):
        with tempfile.TemporaryDirectory() as folder:
            c,raw,l2 = self.inputs(folder)
            (runtime(c)/'published'/f'{NIGHT}.json').unlink()
            self.assertEqual(self.poll(c,OPEN)['status'],'waiting_for_observing_end')
            self.assertEqual(self.poll(c,DEADLINE)['status'],'waiting_for_raw_quiet')
            self.assertEqual(self.poll(c,DEADLINE+timedelta(minutes=5))['trigger'],'morning_deadline')

    def test_pinned_backlog_waits_for_all_stable_catalogs_after_deadline(self):
        with tempfile.TemporaryDirectory() as folder:
            c,raw,l2 = self.inputs(folder)
            c.update(require_available_l2=True, processing_backlog_nights=[NIGHT])
            self.raw(raw/'OBJ_MP_0001_r_0002.fits','2026-11-19T01:00:00')
            (l2.parent/'L1').mkdir()
            now=max(DEADLINE,datetime.now(TZ))+timedelta(minutes=6)
            self.assertIn(NIGHT,recent_nights(c,now+timedelta(days=10)))
            self.poll(c,now)
            self.assertEqual(self.poll(c,now+timedelta(minutes=5))['status'],'waiting_for_stable_l2_and_l1')
            (l2/'OBJ_TJNL5_0001_r_0001_cat.fits').write_bytes(b'catalog')
            pending=self.poll(c,now+timedelta(minutes=6))
            self.assertEqual((pending['status'],pending['remaining_l2']),('waiting_for_backlog_l2',1))
            (l2/'OBJ_MP_0001_r_0002_cat.fits.gz').write_bytes(b'catalog')
            self.assertEqual(self.poll(c,now+timedelta(minutes=7))['trigger'],'morning_deadline')

    def test_only_three_nights_and_start_of_v2(self):
        c=load_config()
        self.assertEqual(recent_nights(c,OPEN),[NIGHT])
        self.assertEqual(recent_nights(c,OPEN+timedelta(days=3)),['20261121','20261120','20261119'])

    def test_tick_queues_once_at_deadline_without_querying_slurm(self):
        class Clock(datetime):
            current=DEADLINE
            @classmethod
            def now(cls,tz=None):return cls.current

        with tempfile.TemporaryDirectory() as folder:
            c,raw,l2 = self.inputs(folder)
            self.poll(c,DEADLINE-timedelta(minutes=5))
            with patch.object(service,'datetime',Clock),\
                 patch.object(service.subprocess,'check_output',return_value='123;cluster') as command,\
                 patch.object(service,'daily') as daily:
                service.tick(c)
                self.raw(raw/'OBJ_MP_0001_r_0002.fits','2026-11-19T01:00:00')
                Clock.current+=timedelta(minutes=15)
                service.tick(c)
            command.assert_called_once()
            self.assertEqual(command.call_args.args[0][0],'sbatch')
            self.assertEqual(command.call_args.args[0][-1],NIGHT)
            daily.assert_not_called()
            queue=json.loads((runtime(c)/'processing_queue'/f'{NIGHT}.json').read_text())
            self.assertEqual((queue['job_id'],queue['trigger']),('123','morning_deadline'))

    def test_noon_can_publish_if_history_input_cannot_be_read(self):
        with tempfile.TemporaryDirectory() as folder:
            c,raw,l2 = self.inputs(folder)
            with patch('targeted_observing.server_history.ingest',side_effect=OSError('input disappeared')),\
                 patch.object(service.traceback,'print_exc'),\
                 patch.object(service,'plan',return_value=dict(followups=[])) as plan,\
                 patch.object(service,'enqueue_processing') as enqueue:
                self.assertEqual(service.daily_run(c,'20261119'),dict(plan=dict(followups=[])))
            plan.assert_called_once_with('20261119',c,'noon')
            enqueue.assert_not_called()


if __name__=='__main__':
    unittest.main()
