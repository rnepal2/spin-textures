"""Independently verify a balanced endpoint map and summarize uncertainty."""
import argparse
import json
import math
from pathlib import Path

from scipy.stats import beta, fisher_exact


def endpoint(d, n, alpha=.05):
    return (
        float(beta.ppf(alpha/2,d,n-d+1)) if d else 0.,
        float(beta.ppf(1-alpha/2,d+1,n-d)) if d<n else 1.,
    )


def audit(data):
    expected=data['primary_prefix']
    groups={'primary':{}, 'zero_noise':{}, 'paired_dt':{}, 'size':{}}
    sample=round(data['horizon_ps']/data['sample_cadence_ps'])
    persist=round((data['horizon_ps']-data['observe_onset_through_ps'])/data['sample_cadence_ps'])
    cadence=data['sample_cadence_ps']
    totals={}
    primary_by_temperature={}
    for c in data['cohorts']:
        b,t,role,n,d=(c[k] for k in ('field_T','temperature_K','role','n','events'))
        assert (b,t) not in groups[role]
        wanted={'primary':expected,'zero_noise':1,'paired_dt':min(8,expected),'size':min(12,expected)}[role]
        assert len(c['runs'])==len({r['seed'] for r in c['runs']})==n==wanted
        assert all(math.isclose(x,y) for x,y in zip(endpoint(d,n),c['event_fraction_ci95']))
        high_again=0
        counts=0
        for r in c['runs']:
            below=r['samples_below_half_charge']
            assert below==sorted(set(below)) and all(1<=i<=sample for i in below)
            assert (abs(r['final_Q'])<.5)==(sample in below)
            assert r['max_unit_norm_error']<=1e-12
            onset=next((i for i in range(1,sample-persist+1) if set(range(i,i+persist+1))<=set(below)),None)
            assert r['observed']==(onset is not None)
            if onset is not None:
                counts+=1
                assert math.isclose(r['time_ps'],onset*cadence)
                assert math.isclose(r['confirmed_at_ps'],(onset+persist)*cadence)
                assert all(math.isclose(x,y) for x,y in zip(r['loss_bracket_ps'],((onset-1)*cadence,onset*cadence)))
                high_again+=int(any(i not in below for i in range(onset+persist+1,sample+1)))
            else:
                assert math.isclose(r['time_ps'],data['observe_onset_through_ps'])
        assert counts==d
        assert math.isclose(c['survival'][-1]['survival'],1-d/n)
        assert sum(x['events'] for x in c['survival'])==d
        assert sum(x['censored'] for x in c['survival'])==n-d
        groups[role][b,t]=c
        totals.setdefault(role,{'runs':0,'events':0,'any_sample_rebound':0})
        totals[role]['runs']+=n
        totals[role]['events']+=d
        totals[role]['any_sample_rebound']+=high_again
        if role=='primary':
            temp_stats=primary_by_temperature.setdefault(t,{'runs':0,'events':0,'any_sample_rebound':0})
            temp_stats['runs']+=n
            temp_stats['events']+=d
            temp_stats['any_sample_rebound']+=high_again
    p=groups['primary']
    assert len(p)==35 and len(groups['zero_noise'])==7
    assert len({r['seed'] for c in p.values() for r in c['runs']})==len(p)*expected
    assert not ({r['seed'] for c in groups['size'].values() for r in c['runs']} &
                {r['seed'] for c in p.values() for r in c['runs']})
    start=data['initial_states']
    assert all(abs(v['Q']+1)<1e-8 and v['max_tangent_meV']<=2e-6 for v in start.values())
    paired={}
    for (b,t),c in groups['paired_dt'].items():
        coarse={r['seed']:r for r in p[b,t]['runs']}
        assert all(r['seed'] in coarse for r in c['runs'])
        same_status=sum(coarse[r['seed']]['observed']==r['observed'] for r in c['runs'])
        same_status_time=sum(coarse[r['seed']]['observed']==r['observed'] and
                             math.isclose(coarse[r['seed']]['time_ps'],r['time_ps']) for r in c['runs'])
        paired[f'{b:g} T / {t:g} K']=dict(n=c['n'],same_status=same_status,same_status_and_time=same_status_time)
    comparisons={}
    # Two pre-specified held-out style diagnostics, n-wise; not equivalence tests.
    for (b,t),c in groups['size'].items():
        x=c['events']
        y=p[b,t]['events']
        comparisons[f'{b:g} T / {t:g} K']=dict(
            n48=p[b,t]['n'],events48=y,n64=c['n'],events64=x,
            exact95_64=endpoint(x,c['n']),
            fisher_p=float(fisher_exact([[x,c['n']-x],[y,p[b,t]['n']-y]]).pvalue))
    family={}
    for (b,t),c in p.items():
        lo,hi=endpoint(c['events'],c['n'],alpha=.05/len(p))
        family[f'{b:g} T / {t:g} K']=dict(ci95_familywise=[lo,hi], side=('high' if lo>.5 else 'low' if hi<.5 else 'uncertain'))
    return dict(balanced_primary_prefix=expected,totals=totals,paired_dt=paired,
                sensitivity_size=comparisons,simultaneous_50_percent_side=family,
                primary_by_temperature=primary_by_temperature)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    report=json.dumps(audit(json.loads(a.data.read_text())),indent=2,allow_nan=False)+'\n'
    if a.output:
        a.output.write_text(report)
    else:
        print(report,end='')
