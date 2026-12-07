"""Audit paired field experiments and export a compact presentation summary."""
import argparse
import json
from pathlib import Path


def export(paths):
    reports=[json.loads(path.read_text()) for path in paths]
    assert all(r["rows_columns"]==reports[0]["rows_columns"] for r in reports)
    assert all(r["spirit_initialization_revision"]==reports[0]["spirit_initialization_revision"] for r in reports)
    initial_hashes={}
    runs={}
    for r in reports:
        for n,h in r["initial_hashes"].items():
            assert n not in initial_hashes or initial_hashes[n]==h
            initial_hashes[n]=h
        for x in r["runs"]:
            key=tuple(x[k] for k in ("size","dt_ps","ramp_ps","pulse_window_ps","peak_T"))
            assert key not in runs or x==runs[key],f"Inconsistent repeated run {key}"
            runs[key]=x
    assert len(runs)>=27
    for key,x in runs.items():
        assert x["outcome"] in ("lost","retained") and x["max_preprojection_norm_error"]<5e-8
        assert x["max_energy_increase_fixed_field_meV"]<2e-6
        if x["outcome"]=="lost":
            assert len(x["sampled_jump_brackets_ps"])==1
        else:
            assert not x["sampled_jump_brackets_ps"]
    by_case={}
    for k,r in runs.items():
        by_case.setdefault(k[2:],[]).append(r)
    convergence=[]
    for k,variants in sorted(by_case.items()):
        labels={a["outcome"] for a in variants}
        assert len(labels)==1,(k,labels)
        intervals=[r["sampled_jump_brackets_ps"][0] for r in variants if r["sampled_jump_brackets_ps"]]
        if intervals:
            assert max(b[1] for b in intervals)-min(b[0] for b in intervals)<.101,(k,intervals)
        convergence.append(dict(ramp_ps=k[0],pulse_window_ps=k[1],peak_T=k[2],
                                replicas=len(variants),outcome=variants[0]["outcome"],
                                jump_bracket_ps=[min(b[0] for b in intervals),max(b[1] for b in intervals)] if intervals else None))
    compact=lambda r:{k:v for k,v in r.items() if k!="rows"}
    b=[r for k,r in runs.items() if k[0:2]==(48,.001) and k[-1]==8.]
    rises=[compact(r) for r in sorted(b,key=lambda r:r["ramp_ps"]) if r["pulse_window_ps"]==16]
    widths=[compact(r) for r in sorted(b,key=lambda r:r["pulse_window_ps"]) if r["ramp_ps"]==0 and r["pulse_window_ps"]<=4]
    assert len(rises)>=7 and len(widths)>=6
    examples={}
    for name,case in [("step",(48,.001,0.,16.,8.)),("ramp8",(48,.001,8.,16.,8.))]:
        r=runs[case]
        keep={t for bracket in r["sampled_jump_brackets_ps"] for t in bracket}
        examples[name]=[[round(v,5) if i!=4 else round(v,4) for i,v in enumerate(x)]
                        for k,x in enumerate(r["rows"])
                        if k%4==0 or x[0] in keep]
    return dict(schema_version=1,rows_columns=reports[0]["rows_columns"],initial_hashes=initial_hashes,
                spirit_initialization_revision=reports[0]["spirit_initialization_revision"],
                n_runs=len(runs),convergence=convergence,base_rises=rises,base_widths=widths,
                examples=examples,matrix=[compact(r) for r in runs.values()])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("inputs",nargs="+",type=Path)
    a=p.parse_args()
    a.output.write_text(json.dumps(export(a.inputs),separators=(",",":"),allow_nan=False)+"\n")
