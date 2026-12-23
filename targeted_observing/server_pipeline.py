"""Only single-night known extraction and unknown search, sharing one input manifest."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

from astropy.table import Table

from .science_manifest import build as build_manifest, load as load_manifest
from .server_common import load_config, runtime, lock, write_json, utc_now, TZ, atomic_write, processed_roots
from .server_history import ingest
from .server_quality import configured_exclusion


def run(command, config, cwd=None, acceptable=()):
    env=os.environ.copy();env['PYTHONPATH']=str(config['base'])+os.pathsep+env.get('PYTHONPATH','')
    env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    print('[RUN]', ' '.join(map(str,command)),flush=True)
    result=subprocess.run(list(map(str,command)),cwd=cwd,env=env)
    if result.returncode and result.returncode not in acceptable:
        raise subprocess.CalledProcessError(result.returncode,command)
    return result.returncode


def iers_path(config):
    return Path(config['base'])/'targeted_observing/cache'/config['iers_file']


def known_file(task):
    row,night,config,parts=task;root=Path(config['base'])/'known_asteroid'
    run([config['python'],root/'match_single_night.py',night,'--root',config['processed_root'],
         '--outdir',parts.parent,'--parts-dir',parts,'--file',row['file'],
         '--file-regex',r'.*\.(fits|fits\.gz)$','--astorb',root/'astorb.dat',
         '--iers-file',iers_path(config),
         '--sep-arcsec',1,'--mask-sep-arcsec',1.5,'--njobs',1,
         '--log',parts/(row['exposure_uid']+'.log')],config)
    return row['file']


def snapshot_previous(night,config,l4,work):
    destination=runtime(config)/'result_revisions'/night/datetime.now(TZ).strftime('%Y%m%dT%H%M%S%f')
    destination.mkdir(parents=True)
    for path in l4.iterdir():
        if path.is_file() and path.name.startswith(night+'_'):
            shutil.copy2(path,destination/path.name)
    # Move only derived work and old package artifacts, never raw/L1/L2.
    for folder in ('mask_gaia','tracklets_linreproj','rr_links','analysis'):
        p=work/folder
        if p.exists():shutil.move(str(p),destination/folder)
    for name in ('known_asteroid_parts',):
        if (l4/name).exists():shutil.move(str(l4/name),destination/name)
    for prefix,label in ((Path(config['base'])/'heliolincrr/review_packages','review_package'),
                         (Path(config['base'])/'heliolincrr/plots','plots'),
                         (Path(config['base'])/'known_asteroid/plots','known_plots')):
        if (prefix/night).exists():shutil.move(str(prefix/night),destination/label)
    return destination


def publish_l4_alias(night, l4, legacy_root):
    """Keep the existing website reader's per-night result path available."""
    if not legacy_root:
        return
    alias = Path(legacy_root)/night/'L4'
    if alias.resolve() == l4.resolve():
        return
    alias.parent.mkdir(exist_ok=True)
    try:
        alias.symlink_to(l4.resolve(), target_is_directory=True)
    except FileExistsError:
        if alias.resolve() != l4.resolve():
            raise FileExistsError(f'Existing L4 at {alias} differs from {l4}')


def process(night,config):
    from .reference_guard import ensure_iers
    try:
        if not configured_exclusion(config,night):
            ensure_iers(config)
    except Exception as exc:
        # Keep normal pipeline failure receipts if the strict validation below fails.
        print('[WARNING] automatic IERS recovery failed:',repr(exc),flush=True)
    with lock(runtime(config)/'locks/references.lock',shared=True):
        return _process(night,config)


def _process(night,config):
    invalid=configured_exclusion(config,night)
    if invalid:
        result=dict(night=night,status='excluded_invalid_night',known_complete=False,
                    unknown_complete=False,reason=invalid['reason'],updated_at=utc_now())
        write_json(runtime(config)/'processing'/f'{night}.json',result)
        return result
    base=Path(config['base']);l4=Path(config['processed_root'])/night/'L4'
    work=base/'data/heliolincrr'/night
    state=runtime(config)/'processing'/f'{night}.json'
    l4.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
    with lock(runtime(config)/'locks'/f'processing_{night}.lock'):
        manifest_path=runtime(config)/'manifests'/f'{night}_science.json'
        manifest=build_manifest(night,config['processed_root'],manifest_path)
        atomic_write(l4/f'{night}_file_manifest.txt',manifest_path.with_suffix('.txt').read_bytes())
        write_json(l4/f'{night}_science_manifest.json',manifest)
        if not manifest['accepted']:
            result=dict(night=night,status='no_valid_science_inputs',known_complete=False,unknown_complete=False,
                        rejected=manifest['rejected'],updated_at=utc_now(),previous_results_kept_for_audit=True)
            old=l4/f'{night}_known_asteroid_status.json'
            if old.exists():
                saved=runtime(config)/'result_revisions'/night/('invalid_input_status_'+datetime.now(TZ).strftime('%Y%m%dT%H%M%S%f')+'.json')
                saved.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(old,saved)
            write_json(old,result)
            write_json(l4/f'{night}_v2_pipeline_status.json',result)
            write_json(state,result)
            # Do not overwrite a previous valid scientific result with a false
            # empty-complete state when every input is stale or malformed.
            return result
        previous=json.loads(state.read_text()) if state.exists() else {}
        code_files=[Path(__file__),Path(__file__).with_name('science_manifest.py'),
                    Path(__file__).parent/'unknown_pipeline/exposure_timing.py',
                    Path(__file__).with_name('catalog_names.py'),Path(__file__).with_name('l1_image.py')]
        code_files+=sorted((base/'known_asteroid').glob('*.py'))+sorted((base/'heliolincrr').glob('*.py'))
        code_hash=hashlib.sha256(b''.join(p.read_bytes() for p in code_files)).hexdigest()
        identity=manifest['input_signature']+code_hash
        if previous.get('identity')==identity and previous.get('status')=='complete':return previous
        result=dict(night=night,status='running',identity=identity,input_signature=manifest['input_signature'],
                    inputs=len(manifest['accepted']),known_complete=False,unknown_complete=False,started_at=utc_now())
        write_json(state,result)
        try:
            # Validate once under the shared reference lock, before launching workers.
            from .reference_update import validate_iers
            result['iers']=validate_iers(iers_path(config))
            result['previous_results']=str(snapshot_previous(night,config,l4,work))
            write_json(l4/f'{night}_known_asteroid_status.json',dict(night=night,known_complete=False,
                status='running',pipeline_version=config['version'],input_signature=manifest['input_signature']))
            parts=l4/'known_asteroid_parts';parts.mkdir(exist_ok=True)
            # Old automatic pipelines are retired: successful per-file tasks are
            # the only denominator, including valid files with zero asteroids.
            with ThreadPoolExecutor(max_workers=config['workers']) as pool:
                completed=list(pool.map(known_file,[(r,night,config,parts) for r in manifest['accepted']]))
            load_manifest(manifest_path)  # Fail if input changed during extraction.
            run([config['python'],base/'known_asteroid/merge_night_parts.py',night,
                 '--parts-dir',parts,'--outdir',l4],config)
            known_status_path=l4/f'{night}_known_asteroid_status.json'
            known_status=json.loads(known_status_path.read_text())
            known_status.update(pipeline_version=config['version'],input_signature=manifest['input_signature'],
                                input_files=completed,known_complete=True,submission_status='held_contacts_pending')
            write_json(known_status_path,known_status)
            result['known_complete']=True;write_json(state,result)
            ingest(config,[night])
            tonight=datetime.now(TZ).strftime('%Y%m%d')
            if night>=config['history_start']:
                event=runtime(config)/'events'/tonight/('history_'+night+'_'+manifest['input_signature'][:16]+'.json')
                write_json(event,dict(reason='new_actual_known_detections',night=night,
                    request_sha256='history:'+manifest['input_signature'],updated_at=utc_now()))
            # Generate the existing known PSV without invoking a submission API.
            matched=l4/f'{night}_matched_asteroids.fits'
            if matched.exists() and len(Table.read(matched)):
                run([config['python'],base/'known_asteroid/export_ades.py','--fits',matched,
                     '--out',l4/f'{night}_matched_asteroids_ades.psv','--obs-code','327'],config)
            if config.get('known_auto_submit'):
                if not config.get('submission_contacts_confirmed'):
                    raise RuntimeError('Known automatic submission requires confirmed contacts')
                if not (base/'data/MPC_SUBMISSION_HOLD').exists():
                    run(['bash',base/'known_asteroid/slurm_merge_submit.sh',night,'true'],config)
            # Supplemental objects stay outside asteroid history and MPC exports.
            extra_args=[]
            try:
                from .extra_ephemeris import screen
                result['extra_ephemeris']=screen(night,config,manifest,l4)
                extra_args=['--extra-ephemeris',l4/f'{night}_extra_ephemeris.fits']
            except Exception as exc:
                result['extra_ephemeris']=dict(status='degraded',error=repr(exc))
                print('[WARNING] supplemental screening unavailable:',repr(exc),flush=True)
            write_json(state,result)
            unknown=base/'heliolincrr';py=config['unknown_python'];workers=config['workers']
            non_mp_max_gap_args = ['--non-mp-max-gap-minutes', '60'] if night >= '20261124' else []
            non_mp_pairing_args = ['--non-mp-pairing', 'rolling'] if night >= '20261125' else []
            # All arguments and paths are explicit; there is no 15-night stage,
            # old followup state, unknown submit export or watcher invocation.
            commands=[
                [py,unknown/'mask_gaia.py',night,'--root',config['processed_root'],
                 '--out-root',base/'data/heliolincrr','--science-manifest',manifest_path,
                 '--gaia-dir',config['gaia_dir'],'--gaia-cone-deg','5','--match-arcsec','1.5',
                 '--mag-psf-max','21','--require-flag0','--max-residual-rows','3000','--nproc',workers],
                [py,unknown/'make_tracklet_linreproj.py',night,'--root',base/'data/heliolincrr',
                 '--input-subdir','mask_gaia','--outdir',work/'tracklets_linreproj',
                 '--science-manifest',manifest_path,'--mag-max','0','--vmin','5','--vmax','750',
                 '--non-mp-min-gap-minutes','10',*non_mp_max_gap_args,*non_mp_pairing_args,
                 '--dmag-max','1','--r-static','2','--min-repeat','2','--erode-pix','30',
                 '--fallback-margin','.1','--nproc',workers,'--edge-pix','500',
                 '--skip-common-area','--max-tracklets-per-group','100000'],
                [py,unknown/'merge_tracklets_night.py',night,'--root',base/'data/heliolincrr',
                 '--tracklet-dir',work/'tracklets_linreproj','--out',work/'tracklets_linreproj'/f'tracklets_{night}_ALL.fits',
                 '--overwrite','--write-index','--allow-empty'],
                [py,unknown/'run_linear_links_from_tracklets.py','--infile',work/'tracklets_linreproj'/f'tracklets_{night}_ALL.fits',
                 '--outdir',work/'rr_links','--speed-thresh-arcsec-per-hour','5','--direction-thresh-deg','10','--require-shared-endpoint'],
                [py,unknown/'orbit_confirm_links.py','--rr-dir',work/'rr_links','--tracklets',work/'tracklets_linreproj'/f'tracklets_{night}_ALL.fits',
                 '--cores',workers,'--log-every','500'],
                [py,unknown/'summarize_single_night.py',night,'--processed-root',config['processed_root'],
                 '--root-out',base/'data/heliolincrr','--rr-subdir','rr_links',
                 '--summary-json',work/'analysis'/f'{night}_single_night_summary.json',
                 '--unknown-json',l4/f'{night}_unknown_links.json','--unknown-fits',l4/f'{night}_unknown_links.fits','--require-mask15',*extra_args],
            ]
            for command in commands:
                load_manifest(manifest_path)
                run(command,config,cwd=unknown)
            with lock(runtime(config)/'locks/trksub.lock'):
                run([py,unknown/'assign_unknown_trksub.py',night,'--mode','single-night',
                     '--catalog',l4/f'{night}_unknown_links.json','--fits',l4/f'{night}_unknown_links.fits',
                     '--summary-json',work/'analysis'/f'{night}_single_night_summary.json',
                     '--history',base/'data/heliolincrr/trksub_history.jsonl'],config,cwd=unknown)
            run([py,unknown/'unknown_morphology.py',night,'--processed-root',config['processed_root'],
                 '--gaia-dir',config['gaia_dir'],'--mask-dir',work/'mask_gaia','--workers',min(workers,4)],config,cwd=unknown)
            limited=run([py,unknown/'check_unknown_review_count.py',night,'--processed-root',config['processed_root'],
                         '--maximum',config['max_unknown_review']],config,cwd=unknown,acceptable=(20,))==20
            if not limited:
                run([py,unknown/'plot_unknown_links.py',night,'--reviewable-only','--processed-root',config['processed_root'],
                     '--root-out',base/'data/heliolincrr','--plot-root',unknown/'plots'],config,cwd=unknown)
            result.update(search_complete=True,review_limited=limited);write_json(state,result)
            return finish_outputs(night,config,result,limited)
        except Exception as exc:
            result.update(status='failed',error=str(exc),updated_at=utc_now())
            write_json(state,result)
            raise


def finish_outputs(night,config,result,limited=False,*,known_plots_only=False,output_root=None):
    base=Path(config['base']);unknown=base/'heliolincrr';py=config['unknown_python']
    output_root = Path(output_root or config['processed_root'])
    l4=output_root/night/'L4';work=base/'data/heliolincrr'/night
    manifest_path=runtime(config)/'manifests'/f'{night}_science.json'
    load_manifest(manifest_path)
    if not limited and not known_plots_only:
        run([py,unknown/'package_unknown_review.py',night,'--processed-root',output_root,
             '--root-out',base/'data/heliolincrr','--plot-root',unknown/'plots',
             '--out-root',unknown/'review_packages','--make-tar'],config,cwd=unknown)
    matched=l4/f'{night}_matched_asteroids.fits'
    if matched.exists() and len(Table.read(matched)):
        if not known_plots_only:
            historical=config.get('historical_processed_root')
            archive_args=['--historical-processed-root',historical] if historical else []
            with lock(runtime(config)/'locks/known_history.lock'):
                run([config['python'],base/'known_asteroid/update_all_matched_history.py',
                     '--processed-root',config['processed_root'],*archive_args,'--night',night,
                     '--history-dir',base/'known_asteroid/runtime/history'],config)
        run([config['python'],base/'known_asteroid/plot_known_asteroids.py',night,
             '--processed-root',output_root,'--plot-root',base/'known_asteroid/plots',
             '--survey-plan',base/'survey/runtime/plans'/f'{night}_plan.json',
             '--survey-history',base/'survey/runtime/history/exposure_history.fits',
             '--survey-footprints',base/'survey/footprints/survey_fov_footprints_with_visibility.fits',
             '--science-manifest',manifest_path,
             '--all-matched-path',base/'known_asteroid/runtime/history/all_matched_asteroids.fits'],config)
    load_manifest(manifest_path)
    trk_log=work/'tracklets_linreproj/make_tracklet.log'
    gate_lines=[line for line in trk_log.read_text().splitlines() if 'exceeds max_tracklets_per_group=' in line] if trk_log.exists() else []
    result.pop('error',None)
    result.update(status='complete',unknown_complete=True,review_package_complete=not limited,
                  dense_groups_excluded=gate_lines,review_limited=limited,
                  unknown_submission='website_only',completed_at=utc_now())
    publish_l4_alias(night,l4,config.get('legacy_l4_root'))
    write_json(l4/f'{night}_v2_pipeline_status.json',result)
    write_json(runtime(config)/'processing'/f'{night}.json',result)
    with lock(runtime(config)/'locks'/f'enqueue_{night}.lock'):
        queue=runtime(config)/'processing_queue'/f'{night}.json'
        if queue.exists():
            value=json.loads(queue.read_text());value.update(status='complete',repair_in_progress=False,
                                                           completed_at=result['completed_at'])
            write_json(queue,value)
    return result


def resume_review(night,config):
    if configured_exclusion(config,night):raise ValueError('Excluded night cannot resume')
    with lock(runtime(config)/'locks/references.lock',shared=True),\
         lock(runtime(config)/'locks'/f'processing_{night}.lock'):
        state=runtime(config)/'processing'/f'{night}.json';result=json.loads(state.read_text())
        if not result.get('known_complete') or not (result.get('search_complete') or
                'package_unknown_review.py' in result.get('error','')):
            raise ValueError('Resume requires a known-complete night that failed specifically at review packaging')
        manifest=load_manifest(runtime(config)/'manifests'/f'{night}_science.json')
        if not manifest['accepted']:raise ValueError('No accepted science inputs to resume')
        if result['input_signature']!=manifest['input_signature']:raise ValueError('Science input signature changed')
        input_dir=manifest.get('input_dir')
        root=Path(input_dir).parent.parent if input_dir else Path(config['processed_root'])
        if root not in processed_roots(config):raise ValueError('Manifest uses an unconfigured processed root')
        limited=bool(result.get('review_limited',False))
        archive=Path(config['base'])/'heliolincrr/review_packages'/f'{night}_unknown_review.tar.gz'
        known_plots_only=('plot_known_asteroids.py' in result.get('error','')
                          and (limited or archive.is_file()))
        write_json(runtime(config)/'repair_audit'/night/'before_review_resume.json',result)
        result.update(status='resuming_review',search_complete=True,review_resume_started_at=utc_now())
        write_json(state,result)
        try:return finish_outputs(night,config,result,limited,known_plots_only=known_plots_only,output_root=root)
        except Exception as exc:
            result.update(status='failed',error=str(exc),updated_at=utc_now());write_json(state,result)
            raise


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--night',required=True);p.add_argument('--config')
    p.add_argument('--resume-review',action='store_true')
    a=p.parse_args();print(json.dumps((resume_review if a.resume_review else process)(a.night,load_config(a.config)),indent=2))
