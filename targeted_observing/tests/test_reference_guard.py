from unittest.mock import patch

import numpy as np
import pytest
from astropy.time import Time
from known_asteroid.field_angles import bind_field_angles,verify_angles
from targeted_observing.extra_ephemeris import orbital_plane,satellites,K,SATELLITES
from targeted_observing import server_publish as pub
from targeted_observing import reference_guard as guard


def angular_separation(lon,lat,x,y):
    from astropy.coordinates import angular_separation as sep
    return np.rad2deg(sep(*np.deg2rad([lon,lat,x,y])))


class BrokenQuery:
    def query_mixed_cat(self,*args):
        return angular_separation(*args)


def test_radian_adapter_does_not_modify_other_queries():
    q=BrokenQuery()
    with pytest.raises(ValueError):
        verify_angles(q.query_mixed_cat)
    bind_field_angles(q)
    verify_angles(q.query_mixed_cat)
    with pytest.raises(ValueError):
        verify_angles(BrokenQuery().query_mixed_cat)


def test_three_conics_at_perihelion_and_quarter_circle():
    q=np.array([1.,1.,1.]);e=np.array([0.,1.,1.5])
    x,y=orbital_plane(np.array([[0.]*3,[np.pi/2/K]*3]),q,e)
    np.testing.assert_allclose(x[0],q,atol=1e-12)
    np.testing.assert_allclose(y[0],0,atol=1e-12)
    np.testing.assert_allclose([x[1,0],y[1,0]],[0,1],atol=1e-12)
    np.testing.assert_allclose(np.hypot(x,y)+e*x,q[None,:].repeat(2,axis=0)*(1+e),atol=1e-12)


def test_satellites_wrap_and_refuse_extrapolation(tmp_path):
    p=tmp_path/'satellites.npz'
    data=np.zeros((len(SATELLITES),49,3))
    data[:,:,0]=np.linspace(359.5,360.5,49)%360
    np.savez(p,ids=SATELLITES,names=list(map(str,SATELLITES)),start='2026-12-20',stop='2026-12-21',values=data)
    _,ra,_=satellites(p,Time(['2026-12-20T12:15:00']))
    assert abs(ra[0,0]-.5/48)<1e-6
    with pytest.raises(ValueError):
        satellites(p,Time(['2026-12-22']))


def test_early_refresh_keeps_valid_table_on_network_error(tmp_path):
    c=dict(base=str(tmp_path),iers_file='current')
    with patch.object(guard,'validate_iers',return_value=dict(prediction_age_days=12)), \
         patch.object(guard,'download',side_effect=OSError('offline')):
        assert 'offline' in guard.ensure_iers(c)['warning']


def test_plot_failure_still_publishes_and_retries_only_graphics(tmp_path):
    c=dict(base=str(tmp_path),version='test')
    night='20991220'
    plan=dict(night=night,start_local='2099-12-20T17:42:00+08:00',end_local='2099-12-21T06:08:00+08:00',
              rows=[],verification=dict(passed=True),followups=[])
    (tmp_path/'script').mkdir()
    (tmp_path/'survey/runtime/plans').mkdir(parents=True)
    with patch.object(pub.subprocess,'run',side_effect=OSError('offline')), \
         patch.object(pub,'observing_solar_crossings',return_value={}), \
         patch.object(pub,'observing_times_text',return_value='times'), \
         patch.object(pub,'controller_text',return_value='verified list'), \
         patch('targeted_observing.script_retention.cleanup'):
        meta=pub.publish(plan,c,'mock')
    assert meta['plots']['status']=='retry_required'
    current=tmp_path/'script/current_plan.txt'
    assert current.read_text()=='verified list'
    current.write_text('untouched')
    with patch.object(pub,'render_revision',return_value=({},None)),patch.object(pub,'install_plots'):
        assert pub.retry_plots(c,night)['status']=='complete'
    assert current.read_text()=='untouched'


def test_comet_offset_needs_motion_and_consistent_residuals():
    from astropy.table import Table
    from targeted_observing.extra_ephemeris import confirm_matches
    t=Table(dict(name=['comet A']*4,kind=['comet']*4,objID=[1,2,3,4],current=[True]*4,
                 mid_mjd=61000+np.arange(4)/48,ra=[10.]*4,dec=[20.]*4,sep_as=[2.6]*4,
                 dra_as=[2.5,2.6,2.7,-2.6],ddec_as=[0.]*4,mask=[False]*4))
    confirm_matches(t)
    assert not any(t['mask'])
    t['ra']+=np.arange(4)*.002
    confirm_matches(t)
    assert list(t['mask'])==[True,True,True,False]
    t['current'][1]=False
    t['mask'][:]=False
    confirm_matches(t)
    assert not any(t['mask'])
