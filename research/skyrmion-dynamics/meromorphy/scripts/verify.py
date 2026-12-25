"""Validate archived data, key article numbers, and plotted inputs."""
import csv
import hashlib
import json
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import binomtest
from src.atomistic import TriangularLattice

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'

def load(z,path):
    return [json.loads(line) for line in z.read(path).decode().splitlines()]

def check():
    # This is an integrity and result audit, not a new numerical experiment.
    for line in (DATA/'SHA256SUMS').read_text().splitlines():
        expected,name=line.split('  ',1)
        assert hashlib.sha256((DATA/name).read_bytes()).hexdigest()==expected,name
    for n in (48,64,96):
        a=np.load(DATA/f'initial/initial-{n}.npy')
        assert a.shape==(n,n,3) and np.max(abs(np.linalg.norm(a,axis=-1)-1))<1e-10
        assert abs(TriangularLattice(n,n,True).charge(a)+1)<1e-8
    with zipfile.ZipFile(DATA/'trajectory-evidence.zip') as z:
        assert z.testzip() is None
        records=load(z,'revision3/data/field.jsonl')
        assert len(records)==255
        assert not any(r['outcome']=='lost' for r in records if r['peak_T']<=6.25)
        long=load(z,'revision6/data/long.jsonl')
        table={r['gap_ps']:r['outcome'] for r in records+long if r['peak_T']==7.25}
        for g in (5,12,20):assert table[g]=='lost'
        for g in (2.5,8,16,30):assert table[g]=='retained'
        high=load(z,'revision6/data/highstrip.jsonl')
        assert next(r for r in high if r['n']==48 and r['single'] and r['peak_T']==7.396)['outcome']=='retained'
        assert next(r for r in high if r['n']==48 and r['single'] and r['peak_T']==7.397)['outcome']=='lost'
        asym=load(z,'revision6/data/asymmetric-controls.jsonl')
        assert {r['peak_T']:r['outcome'] for r in asym}=={7.25:'lost',7.3:'retained',7.375:'retained'}
        torque=load(z,'revision3/data/bracket.jsonl')
        assert {(r['torque_T'],r['duration_ps']):r['outcome'] for r in torque}=={(3.6,4):'retained',(3.7,4):'lost',(4,2):'retained',(4,3):'lost'}
        warm=load(z,'warm-n48-dt0.002-seed762119.jsonl')+load(z,'warm-n48-dt0.002-seed763000.jsonl')
        counts={}
        for t in (20,40):
            subsets=[[r for r in warm if r['T_K']==t and r['mode']=='double' and r['gap_ps']==g] for g in (2.5,5)]
            counts[t]=[(sum(r['outcome']=='lost' for r in s),len(s)) for s in subsets]
            a,b=[{r['seed']:r['outcome'] for r in s} for s in subsets]
            assert a.keys()==b.keys()
            assert all(r['outcome']==r['equal_horizon_outcome'] for s in subsets for r in s)
            discordant=[sum(a[k]=='retained' and b[k]=='lost' for k in a),sum(a[k]=='lost' and b[k]=='retained' for k in a)]
            assert discordant==[10,0] and np.isclose(binomtest(10,10).pvalue,.001953125)
        assert counts=={20:[(0,24),(10,24)],40:[(10,48),(20,48)]}
    with np.load(DATA/'movies/field-gap-2.5.npz') as a, np.load(DATA/'movies/field-gap-5.npz') as b:
        assert abs(a['rows'][-1,2]+1)<1e-6 and abs(b['rows'][-1,2])<1e-6
        assert a['spins'].shape[0]==b['spins'].shape[0]==241
    rows={}
    for filename,column in [('warm-labels.csv','after'),('60K-labels.csv','final_outcome')]:
        for r in csv.DictReader((DATA/'atlas'/filename).open()):
            k=(int(r['temperature_K']),float(r['field_T']),float(r['torque_equiv_T']),int(r['seed']))
            assert k not in rows
            rows[k]=r[column]
    atlas={t:Counter(v for k,v in rows.items() if k[0]==t) for t in (20,40,60)}
    assert atlas[20]=={'skyrmion':100,'interior':126,'edge':103,'unresolved':17}
    assert atlas[40]=={'skyrmion':136,'interior':218,'edge':50,'unresolved':142}
    assert atlas[60]=={'interior':376,'unresolved':248}
    stress={t:Counter(v for k,v in rows.items() if k[:3]==(t,5.55,.2)) for t in (40,60)}
    assert stress[40]=={'skyrmion':5,'unresolved':1}
    assert stress[60]=={'interior':16,'unresolved':4}
    result=dict(field_grid=len(records),warm_loss_counts=counts,atlas_counts=atlas,matched_stress_point=stress)
    print(json.dumps(result,indent=2))
    return result

def render_check(out):
    """Compare decoded figures/videos with the article's recorded render."""
    from PIL import Image
    import subprocess
    expected=json.loads((DATA/'render-reference.json').read_text())
    for name,meta in expected['images'].items():
        a=np.asarray(Image.open(out/name))
        assert list(a.shape)==meta['shape'],name
        assert hashlib.sha256(a.tobytes()).hexdigest()==meta['pixel_sha256'],name
        print(name,'pixel-identical')
    for name,meta in expected['movies'].items():
        raw=subprocess.check_output(['ffmpeg','-v','error','-i',str(out/name),'-f','framemd5','-'],text=True)
        hashes=[r.split(',')[-1].strip() for r in raw.splitlines() if not r.startswith('#')]
        assert len(hashes)==meta['frames'],name
        assert hashlib.sha256('\n'.join(hashes).encode()).hexdigest()==meta['ordered_frame_hash_sha256'],name
        print(name,f'{len(hashes)} decoded frames identical')
