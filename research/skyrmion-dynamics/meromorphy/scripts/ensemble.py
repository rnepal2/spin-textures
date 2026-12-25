"""Computation-heavy replay of selected complete original experimental cohorts."""
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import zipfile

from .field import read_state, run
from .thermal import run as warm
from .torque import torque_run

ARCHIVE=Path(__file__).resolve().parents[1]/'data/trajectory-evidence.zip'
COHORTS={
    'field-grid':['revision3/data/field.jsonl'],
    'torque-grid':['revision3/data/torque.jsonl'],
    'warm-pairs':['warm-n48-dt0.002-seed762119.jsonl','warm-n48-dt0.002-seed763000.jsonl'],
    'breathing':['revision6/data/long.jsonl'],
}

def replay(cohort,out,fk,tk,workers=2):
    # Read the prespecified inputs from the immutable archive, not from a
    # reconstructed parameter grid; this also preserves all original seeds.
    with zipfile.ZipFile(ARCHIVE) as z:
        rows=[json.loads(row) for f in COHORTS[cohort] for row in z.read(f).decode().splitlines()]
    starts={n:read_state(n)[:2] for n in sorted({r['n'] for r in rows})}
    destination=out/f'{cohort}.jsonl'
    done={}
    if destination.exists():
        for line in destination.read_text().splitlines():
            r=json.loads(line)
            done[r['record_index']]=r
    def task(pair):
        index,old=pair
        L,s=starts[old['n']]
        if cohort=='warm-pairs':
            r=warm(L,s,old['peak_T'],old['width_ps'],old['gap_ps'],old['T_K'],old['seed'],
                   old['dt_ps'],18.,2 if old['dt_ps']==.002 else 1,
                   old['mode']=='single',old['mode']=='baseline')
        elif cohort=='torque-grid':
            r=torque_run(tk,L,s,old['torque_T'],old['duration_ps'],old['dt_ps'],
                         recovery=old['recovery_ps'],cad=.5)
        else:
            r=run(fk,L,s,old['peak_T'],old['width_ps'],old['gap_ps'],old['dt_ps'],
                  recovery=old['recovery_ps'],cadence=.2 if cohort=='breathing' else .1,
                  alpha=old['alpha'],single=old['single'])
        return dict(record_index=index,archived_outcome=old['outcome'],**r)
    with ThreadPoolExecutor(max_workers=workers) as pool,destination.open('a',buffering=1) as file:
        futures=[pool.submit(task,p) for p in enumerate(rows) if p[0] not in done]
        for f in as_completed(futures):
            r=f.result()
            done[r['record_index']]=r
            file.write(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n')
            print(r['record_index'],r['archived_outcome'],r['outcome'],flush=True)
    different=[k for k,v in done.items() if v['outcome']!=v['archived_outcome']]
    summary=dict(cohort=cohort,n=len(rows),completed=len(done),different_record_indices=different)
    (out/f'{cohort}-comparison.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary)
    return summary
