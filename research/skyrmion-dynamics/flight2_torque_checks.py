"""Assert numerical and physical controls; report mismatches rather than hide them."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from flight2_torque import AMPLITUDES,AUDIT,GEOMETRIES,STRONG,TRANSPORT


def key(r):
    return r['across'], r['ny'], r['B_DL_T'], r['pulse_ps'], r['recovery_ps'], r['dt_ps']


def control(data):
    index={key(r):r for r in data['cases']}
    assert len(index)==len(data['cases'])==len(TRANSPORT+AUDIT+STRONG)
    assert set(index)==set(TRANSPORT+AUDIT+STRONG)
    for case,r in index.items():
        t=np.array([z[0] for z in r['trace']])
        np.testing.assert_allclose(np.diff(t),1,atol=1e-9)
        assert abs(t[-1]-case[3]-case[4])<1e-9
        assert abs(r['field_T']-4)<1e-12
        assert abs(r['trace'][0][1]+1)<.005
        assert r['maximum_pre_normalization_error']<1e-6
    zero=[]
    for g,w in GEOMETRIES:
        z = index[g,w,0.,80,24,.004]['final']
        drift=float(np.hypot(z['dx_nm'],z['dy_nm']))
        assert abs(z['Q']+1.)<.005 and drift<1e-4
        zero.append({'geometry':g,'rows':w,'drift_nm':drift})
    symmetry=[]
    for g,w in GEOMETRIES:
        for b in (.005,.02,.05,.1,.2):
            plus,minus=(index[g,w,s*b,80,24,.004]['fit_6_18ps'] for s in (1,-1))
            assert plus and minus
            assert plus['vy_nm_ps']>0>minus['vy_nm_ps']
            v_plus=np.array([plus['vx_nm_ps'],plus['vy_nm_ps']])
            v_minus=np.array([minus['vx_nm_ps'],minus['vy_nm_ps']])
            err=float(np.linalg.norm(v_plus+v_minus)/np.linalg.norm(v_plus))
            assert err<.01
            symmetry.append({'geometry':g,'rows':w,'mT':b*1000,'relative_mismatch':err})
    reference=[index['periodic',48,b,80,24,.004]['fit_6_18ps']['speed_m_s']/b
               for b in AMPLITUDES if 0<b<=.2]
    assert np.ptp(reference)/np.mean(reference)<.03
    wide={}
    for g,w in GEOMETRIES:
        r=index[g,w,.005,80,24,.004]
        wide[(g,w)]=r['fit_20_60ps']['angle_deg']
    assert abs(wide['periodic',48]-wide['open',64])<2.
    assert abs(wide['open',48]-wide['open',64])>3.
    audit=[]
    for g,w,b,p,rec,step in AUDIT:
        fine=index[g,w,b,p,rec,step]
        coarse=index[g,w,b,p,rec,2*step]
        assert fine['fit_6_18ps'] and coarse['fit_6_18ps']
        speed_error=abs(fine['fit_6_18ps']['speed_m_s']-coarse['fit_6_18ps']['speed_m_s'])
        angle_error=abs(fine['fit_6_18ps']['angle_deg']-coarse['fit_6_18ps']['angle_deg'])
        assert speed_error<.5 and angle_error<.5
        assert fine['classification']==coarse['classification']
        assert fine['half_Q_crossing_ps']==coarse['half_Q_crossing_ps']
        audit.append({'geometry':g,'rows':w,'mT':b*1000,'speed_error_ms':speed_error,
                      'angle_error_deg':angle_error,'coarse_outcome':coarse['classification'],
                      'fine_outcome':fine['classification']})
    open_loss=[]
    for g,w,b,p,rec,step in TRANSPORT+AUDIT:
        r=index[g,w,b,p,rec,step]
        if g=='open' and r['classification']=='lost_and_recovered_background':
            assert abs(r['final']['Q'])<.025
            assert abs(r['final']['outward_charge']+1)<.025
            assert not r['sampled_branch_slip_end_times_ps']
            assert r['max_charge_balance']<.025
            open_loss.append([w,b,step,r['half_Q_crossing_ps']])
    assert open_loss
    assert index['periodic',48,1.,80,24,.004]['classification'].startswith('retained')
    for case in STRONG:
        strong=index[case]
        assert strong['classification'].startswith('retained')
        assert not strong['sampled_branch_slip_end_times_ps']
        assert max(abs(q[1]+1) for q in strong['trace'])<1e-5
    long_coarse,long_fine=(index['periodic',48,3.,120,40,step]['pulse_end'] for step in (.004,.002))
    np.testing.assert_allclose([long_coarse['dx_nm'],long_coarse['dy_nm']],
                               [long_fine['dx_nm'],long_fine['dy_nm']],atol=.01)
    return dict(total_cases=len(index), zero_control=zero,
                maximal_low_drive_sign_symmetry_error=max(x['relative_mismatch'] for x in symmetry),
                max_low_drive_bulk_slope_spread=float(np.ptp(reference)/np.mean(reference)),
                weak_late_angles_deg={f'{g}-{w}':a for (g,w),a in wide.items()},
                timestep=audit,open_losses=open_loss,
                strong_periodic=[dict(drive_T=b,pulse_ps=p,timestep_fs=1000*step,
                                      classification=index[g,w,b,p,rec,step]['classification'],
                                      half_Q_crossing_ps=index[g,w,b,p,rec,step]['half_Q_crossing_ps'])
                                for g,w,b,p,rec,step in STRONG])


def extended_controls(recovery,replay):
    report={}
    if recovery:
        index={key(r):r for r in recovery['cases']}
        assert len(index)==5
        first_match=[]
        for (g,w,b,p,rec,step),r in index.items():
            assert g=='open' and p==80 and rec==120
            assert not r['sampled_branch_slip_end_times_ps'] and r['max_charge_balance']<1e-8
            if w==48:
                assert r['half_Q_crossing_ps']==[76.,77.]
                assert r['classification']=='lost_and_recovered_background'
                assert abs(r['final']['Q'])<1e-6 and abs(r['final']['outward_charge']+1)<1e-6
                t=next(x[0] for x in r['trace'] if abs(x[1])<.1 and x[7]>0 and x[8]>0 and x[9]<.05)
                assert 114<=t<=116
                first_match.append(dict(drive_mT=1000*b,step_fs=1000*step,background_match_ps=t))
            else:
                assert r['classification'].startswith('retained') and abs(r['final']['Q']+1)<.001
            assert abs(r['trace'][-1][0]-200)<1e-10
        report['extended_recovery_controls']=dict(cases=len(index),first_narrow_background_match=first_match)
    if replay:
        by_boundary={r['across']:r for r in replay['cases']}
        assert set(by_boundary)=={'open','periodic'}
        for geo,r in by_boundary.items():
            assert (r['nx'],r['ny'],r['B_DL_T'],r['pulse_ps'],r['recovery_ps'],r['dt_ps'])==(48,48,1.,36,80,.004)
            assert len(r['trace'])==117 and abs(r['trace'][-1][0]-116)<1e-10
        a,b=by_boundary['open'],by_boundary['periodic']
        assert a['half_Q_crossing_ps']==[49.,50.] and abs(a['final']['outward_charge']+1)<1e-6
        assert abs(a['final']['Q'])<1e-6 and abs(b['final']['Q']+1)<1e-6
        report['matched_replay_controls']=dict(physical_time_ps=116,open_half_charge_ps=a['half_Q_crossing_ps'])
    return report


def export_table(data,path):
    with path.open('w',newline='') as file:
        writer=csv.writer(file)
        writer.writerow(['boundary','rows','drive_mT','pulse_ps','recovery_ps','step_fs',
                         'early_vx_nm_ps','early_vy_nm_ps','early_speed_m_s','early_angle_deg',
                         'late_vx_nm_ps','late_vy_nm_ps','late_speed_m_s','late_angle_deg',
                         'pulse_end_dx_nm','pulse_end_dy_nm','pulse_end_Q','final_Q',
                         'final_outward_charge','half_charge_start_ps','half_charge_end_ps','outcome'])
        for r in data['cases']:
            fit=[]
            for name in ('fit_6_18ps','fit_20_60ps'):
                window=r[name] or {}
                fit.extend(window.get(k) for k in ('vx_nm_ps','vy_nm_ps','speed_m_s','angle_deg'))
            pulse,final=r['pulse_end'],r['final']
            writer.writerow([r['across'],r['ny'],1000*r['B_DL_T'],r['pulse_ps'],r['recovery_ps'],
                             1000*r['dt_ps'],*fit,pulse['dx_nm'],pulse['dy_nm'],pulse['Q'],final['Q'],
                             final['outward_charge'],*(r['half_Q_crossing_ps'] or [None,None]),r['classification']])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('--out',type=Path)
    p.add_argument('--csv',type=Path)
    p.add_argument('--recovery',type=Path)
    p.add_argument('--replay',type=Path)
    a=p.parse_args()
    data=json.loads(a.data.read_text())
    loaded=lambda f: json.loads(f.read_text()) if f else None
    report=control(data)
    report.update(extended_controls(loaded(a.recovery),loaded(a.replay)))
    result=json.dumps(report,indent=2)+'\n'
    if a.csv:
        export_table(data,a.csv)
    if a.out:
        a.out.write_text(result)
    print(result,end='')
