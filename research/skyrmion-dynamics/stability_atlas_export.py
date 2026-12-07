"""Validate and combine complete, independently saved atlas cases."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from stability_atlas_pilot import CADENCE, PULSE, RECOVERY, classify


def export(root, out):
    protocol=json.loads((root/"protocol.json").read_text())
    cases={}
    expected={tuple(x) for x in protocol["cases"]}
    for f in sorted(root.glob("case-*.json")):
        d=json.loads(f.read_text())
        key=tuple(d["case"]); trace=d["trace"]
        assert key not in cases and key in expected, key
        assert d["max_unit_norm_error"]<1e-12
        np.testing.assert_allclose([r[0] for r in trace], np.arange(291)*CADENCE,rtol=0,atol=1e-10)
        assert abs(trace[0][1]+1)<.005 and trace[0][2]==0 and trace[0][3]==0
        assert PULSE+RECOVERY==trace[-1][0]
        # Full 0.4 ps diagnostics remain in per-case workspace files. Preserve
        # dynamic timestamps around the crossing and pulse switch in export.
        actual=classify(trace); on=actual["event"].get("loss_bracket_ps",[])
        saved=[r for k,r in enumerate(trace) if k%5==0 or r[0] in on]
        cases[key]=dict(d,**(actual|{"trace":saved}))
    if set(cases)!=expected:
        raise RuntimeError(f"Waiting for all requested runs: {len(cases)}/{len(expected)}")
    for temp in protocol["temperature_K"]:
        counts=Counter(x["outcome"] for k,x in cases.items() if k[4]==temp)
        print(temp,dict(counts))
    out.write_text(json.dumps(dict(protocol,archived_trace_cadence_ps=2.0,
                       cases=[cases[k] for k in sorted(cases)]),separators=(",",":"),allow_nan=False)+"\n")


if __name__=="__main__":
    a=argparse.ArgumentParser(); a.add_argument("results",type=Path); a.add_argument("output",type=Path)
    p=a.parse_args();export(p.results,p.output)
