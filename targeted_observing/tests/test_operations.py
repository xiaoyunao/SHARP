from contextlib import closing
from datetime import datetime
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from astropy.table import Table

from targeted_observing.server_common import load_config, runtime, write_json, TZ
from targeted_observing.server_quality import MARKER
from targeted_observing.server_history import connect, states, ingest
from targeted_observing.server_pipeline import process
from targeted_observing.science_manifest import build
from targeted_observing.server_publish import observing_times_text
from targeted_observing import server_service as service
from known_asteroid.update_all_matched_history import purge_excluded, iter_matched_files


class OperationsTests(unittest.TestCase):
    def config(self, folder):
        c=load_config();c.update(base=str(Path(folder)/'base'),processed_root=str(Path(folder)/'processed'))
        return c

    def test_l4_alias_exposes_new_products_without_replacing_historical_directory(self):
        from targeted_observing.server_pipeline import publish_l4_alias

        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            night = '20261204'
            archive = root/'archive'
            archive.mkdir()
            l4 = root/'current'/night/'L4'
            write_json(l4/'status.json', dict(status='complete'))
            publish_l4_alias(night,l4,archive)
            publish_l4_alias(night,l4,archive)
            alias = archive/night/'L4'
            self.assertEqual(alias.resolve(), l4.resolve())
            self.assertEqual(json.loads((alias/'status.json').read_text())['status'], 'complete')

            old = archive/'20261203'/'L4'
            old.mkdir(parents=True)
            with self.assertRaises(FileExistsError):
                publish_l4_alias('20261203',l4,archive)
            self.assertFalse(old.is_symlink())

    def test_excluded_night_cannot_recreate_l4_or_reenter_sampling(self):
        with tempfile.TemporaryDirectory() as folder:
            c=self.config(folder);root=Path(c['processed_root'])
            with closing(connect(c)) as db,db:
                db.execute('INSERT INTO exposures VALUES (?,?,?,?,?,?,?,?,?)',('bad','20261117','x',1,'r',30,80,20,'MP'))
                db.execute('INSERT INTO detections VALUES (?,?,?,?)',('bad','4722',.02,1))
                db.execute('INSERT INTO ingested VALUES (?,?)',('20261117','old'))
            write_json(root/'20261117'/MARKER,dict(reason='wrong-night duplicate data'))
            self.assertEqual(states(c),{})
            self.assertEqual(ingest(c,['20261117'])[0]['status'],'excluded_invalid_night')
            self.assertEqual(process('20261117',c)['status'],'excluded_invalid_night')
            self.assertFalse((root/'20261117/L4').exists())
            self.assertEqual(build('20261117',root,Path(folder)/'manifest.json')['accepted'],[])
            with closing(connect(c)) as db:
                self.assertEqual(db.execute('SELECT count(*) FROM ingested').fetchone()[0],0)

    def test_global_history_removes_invalid_night_even_without_new_input(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)/'processed';history=Path(folder)/'history';history.mkdir()
            path=history/'all.fits';state=history/'state.json'
            Table(dict(source_night=['20261117','20261118'],number=[1,2])).write(path)
            write_json(state,dict({'20261117':1,'20261118':1}))
            write_json(root/'20261117'/MARKER,dict(reason='invalid'))
            l4=root/'20261117/L4';l4.mkdir()
            Table(dict(number=[1])).write(l4/'20261117_matched_asteroids.fits')
            purge_excluded(root,path,state)
            self.assertEqual(list(Table.read(path)['source_night']),['20261118'])
            self.assertNotIn('20261117',json.loads(state.read_text()))
            self.assertEqual(iter_matched_files(root),[])

    def test_night_tick_does_not_poll_raw_before_plan_end_plus_five_minutes(self):
        class NightClock(datetime):
            @classmethod
            def now(cls,tz=None):return datetime(2026,11,19,6,10,tzinfo=TZ)
        with tempfile.TemporaryDirectory() as folder:
            c=self.config(folder);revision=Path(folder)/'revision'
            write_json(revision/'plan.json',dict(end_local='2026-11-19T06:08:05+08:00'))
            write_json(runtime(c)/'published/20261118.json',dict(revision=str(revision)))
            with patch.object(service,'datetime',NightClock),patch.object(service.subprocess,'check_output') as submit:
                service.tick(c)
            submit.assert_not_called()
            self.assertFalse((runtime(c)/'l2_watch/20261118.json').exists())

    def test_human_time_file_preserves_a_required_gap(self):
        def row(t):
            return dict(field_id='MP_0010',filter='r',exposure_s=30,mode='EV',candidate_id=None,
                        ra_deg=80.,dec_deg=20.,overhead_start_unix=t,start_unix=t+10,release_unix=t+58)
        plan=dict(night='20261118',start_local='2026-11-18T17:42:00+08:00',
                  end_local='2026-11-19T06:08:05+08:00',
                  rows=[row(1794994920),row(1794995020),row(1794995220)])
        crossings={-10:(1794994920,1795039685),-12:(1794995580,1795039025),-18:(1794997500,1795037085)}
        text=observing_times_text(plan,crossings)
        header=text.split('# 开始本段',1)[0].splitlines()
        self.assertIn('均为北京时间',header[0])
        self.assertIn('列表启动',header[2])
        self.assertEqual(header[3],'# 观测空档')
        for at,start,end in [(4,1794994978,1794995020),(7,1794995078,1794995220)]:
            self.assertEqual(header[at],'#   '+' 至 '.join(
                datetime.fromtimestamp(t,TZ).replace(tzinfo=None).isoformat() for t in (start,end)))
            self.assertIn('的曝光后手动停止',header[at+1])
            self.assertIn('总表下一条 MP_0010 手动继续',header[at+2])
        for level in crossings:
            self.assertIn(f'太阳高度 {level}°',text)
        self.assertIn('曝光开始',text)
        for obsolete in ('+08:00','首曝','；EV','1 帧'):
            self.assertNotIn(obsolete,text)
        self.assertEqual(text.count('开始本段'),3)
        self.assertEqual(sum(line.startswith('MP_0010\t') for line in text.splitlines()),3)
        plan['rows']=[row(1794994920),row(1794994978.5)]
        continuous=observing_times_text(plan,crossings)
        self.assertEqual(continuous.splitlines()[4],'#   无')
        self.assertEqual(continuous.count('开始本段'),1)

    def test_review_resume_rejects_inputs_changed_since_search(self):
        from targeted_observing import server_pipeline as pipeline
        with tempfile.TemporaryDirectory() as folder:
            c=self.config(folder);p=Path(folder)/'catalog.fits';p.write_bytes(b'searched catalog')
            stat=p.stat()
            write_json(runtime(c)/'manifests/20261118_science.json',
                       dict(input_signature='same',accepted=[dict(path=str(p),bytes=stat.st_size,mtime_ns=stat.st_mtime_ns)]))
            write_json(runtime(c)/'processing/20261118.json',dict(known_complete=True,search_complete=True,input_signature='same'))
            p.write_bytes(b'new catalog with changed measurements')
            with patch.object(pipeline,'finish_outputs') as finish:
                with self.assertRaisesRegex(RuntimeError,'Input changed'):pipeline.resume_review('20261118',c)
            finish.assert_not_called()

    def test_known_gif_edge_marker_keeps_frame_shape_and_cutout_extent(self):
        from known_asteroid import plot_known_asteroids as plot

        for x,y in ((140,140),(3,140),(140,276),(279,279)):
            with self.subTest(marker=(x,y)):
                fig,ax=plot.plt.subplots(figsize=(4.4,4.4),dpi=140)
                try:
                    ax.imshow(plot.np.zeros((280,280)),origin='lower')
                    ax.axis('off')
                    plot.draw_hollow_cross(ax,x,y)
                    self.assertEqual(ax.get_xlim(),(-0.5,279.5))
                    self.assertEqual(ax.get_ylim(),(-0.5,279.5))
                    self.assertEqual(plot.buffer_to_array(fig).shape,(616,616,4))
                finally:
                    plot.plt.close(fig)

    def test_failed_known_plot_resume_keeps_completed_review_package(self):
        from targeted_observing import server_pipeline as pipeline

        night='20261118'
        with tempfile.TemporaryDirectory() as folder:
            c=self.config(folder);base=Path(c['base']);historical=Path(folder)/'archive'
            c['historical_processed_root']=str(historical)
            p=historical/night/'L2'/'catalog.fits';p.parent.mkdir(parents=True)
            p.write_bytes(b'searched catalog')
            stat=p.stat()
            write_json(runtime(c)/f'manifests/{night}_science.json',
                       dict(input_dir=str(p.parent),input_signature='same',
                            accepted=[dict(path=str(p),bytes=stat.st_size,mtime_ns=stat.st_mtime_ns)]))
            write_json(runtime(c)/f'processing/{night}.json',dict(
                status='failed',known_complete=True,search_complete=True,input_signature='same',
                error='plot_known_asteroids.py failed'))
            l4=historical/night/'L4';l4.mkdir(parents=True)
            Table(dict(number=[1])).write(l4/f'{night}_matched_asteroids.fits')
            archive=base/'heliolincrr/review_packages'/f'{night}_unknown_review.tar.gz'
            archive.parent.mkdir(parents=True);archive.write_bytes(b'finished archive')
            with patch.object(pipeline,'run') as run:
                self.assertEqual(pipeline.resume_review(night,c)['status'],'complete')
            self.assertFalse((Path(c['processed_root'])/night/'L4').exists())
            run.assert_called_once()
            self.assertEqual(run.call_args.args[0][1].name,'plot_known_asteroids.py')
            self.assertEqual(archive.read_bytes(),b'finished archive')

    def test_reactivation_preserves_noon_and_has_one_reference_check(self):
        from targeted_observing import activate_server_v2 as activation
        class FixedClock(datetime):
            @classmethod
            def now(cls,tz=None):return datetime(2026,11,19,11,tzinfo=TZ)
        with tempfile.TemporaryDirectory() as folder:
            base=Path(folder);write_json(base/'v2/runtime/published/20261119.json',dict(verification=dict(passed=True)))
            write_json(base/'v2/deployment.json',{})
            (base/'data').mkdir();(base/'data/MPC_SUBMISSION_HOLD').touch()
            old='0 7 * * * independent-ep\n# BEGIN SHARP_REFERENCE_UPDATE\nold-reference-entry\n# END SHARP_REFERENCE_UPDATE\n'
            with patch.object(activation,'datetime',FixedClock),\
                 patch.object(activation.subprocess,'check_output',return_value=old),\
                 patch.object(activation.subprocess,'run') as install,patch('builtins.print'):
                activation.activate(base)
            cron=install.call_args.kwargs['input']
            self.assertIn('0 12 * * *',cron)
            self.assertIn('20 10 * * 1',cron)
            self.assertIn('independent-ep',cron)
            self.assertEqual(cron.count('reference_update --enqueue'),1)
            self.assertNotIn('old-reference-entry',cron)


if __name__=='__main__':unittest.main()
