"""Report complete checkpoints only, even when a launcher was interrupted."""
from collections import Counter
import json
from pathlib import Path
p=Path(__file__).parent
for n,expected in [(36,72),(72,80)]:
    final=p/f'{n}.json'
    if final.exists():
        d=json.loads(final.read_text())
        print(n, 'final:', len(d['rows']), '/',expected)
    else:
        rows=[json.loads(x.read_text()) for x in (p/f'{n}.checkpoints').glob('*.json')]
        runs=Counter((r['provenance']['dt_ps'],r['provenance']['period_rows'],r['provenance']['sign'])
                     for r in rows)
        print(n,'checkpointed:',len(rows),'/',expected,sorted(runs.items()))
figures=[x.name for x in p.glob('thermal-gradient-control-*')]
print('Figures:', figures or 'waiting for both cohorts')
completed=list(p.glob('local-audit-checkpoint-*.json'))
print('Independent negative-core position check:',len(completed),'/ 20 complete repeats')
