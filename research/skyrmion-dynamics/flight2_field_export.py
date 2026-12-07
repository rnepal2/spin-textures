"""Export the checked pulse-map cases and all adjacent opposite-outcome intervals."""
from collections import Counter
import argparse
import csv
import json
from pathlib import Path

from flight2_field_map import FIELDS, FOCUS_FIELDS, WIDTHS, new_crossings, parse

KEYS=("peak_T", "pulse_window_ps", "size", "dt_ps", "recovery_ps")


def audit(rows):
    keys=set()
    hashes={}
    lookup={}
    for r in rows:
        k=tuple(r[a] for a in KEYS)
        assert k not in keys, f"Reused protocol: {k}"
        keys.add(k)
        n=r["size"]
        h=r["initial_sha256"]
        assert n not in hashes or hashes[n]==h, f"Inconsistent initialization: {n}"
        hashes[n]=h
        outcome=r["outcome"]
        assert outcome in {"retained","lost","unresolved"}
        if outcome!="unresolved":
            assert r["max_preprojection_norm_error"]<5e-8 and r["max_energy_increase_fixed_field_meV"]<2e-6
            assert len(r["sampled_jump_brackets_ps"])%2==int(outcome=="lost"),r
        lookup[k]=r
    primary=[r for r in rows if (r["size"],r["dt_ps"],r["recovery_ps"])==(48,.002,10.)]
    group={}
    for r in primary:
        group.setdefault(r["peak_T"],[]).append(r)
    intervals = []
    for b, records in sorted(group.items()):
        if b not in set(FIELDS)|set(FOCUS_FIELDS):
            continue
        labels={r["pulse_window_ps"]:r["outcome"] for r in records}
        for lo,hi in new_crossings(records):
            intervals.append(dict(peak_T=b,widths_ps=[lo,hi],outcomes=[labels[lo],labels[hi]]))
    amplitude=[]
    by_width={}
    for r in primary:
        by_width.setdefault(r["pulse_window_ps"],[]).append(r)
    for w in (.75,1.,1.25,2.,4.,8.,16.):
        if w not in by_width:
            continue
        labels={r["peak_T"]:r["outcome"] for r in by_width[w]}
        for lo,hi in new_crossings(by_width[w],"peak_T"):
            amplitude.append(dict(width_ps=w,peaks_T=[lo,hi],outcomes=[labels[lo],labels[hi]]))
    controls=[]
    for r in rows:
        k=tuple(r[a] for a in KEYS)
        if k[2:]==(48,.002,10.):
            continue
        ref=lookup.get((*k[:2],48,.002,10.))
        if ref:
            controls.append(dict(zip(KEYS,k))|dict(baseline_outcome=ref["outcome"],control_outcome=r["outcome"]))
    coarse=[lookup[(b,w,48,.002,10.)] for b in FIELDS for w in WIDTHS if (b,w,48,.002,10.) in lookup]
    diagnostics = [r for r in rows if r["outcome"]!="unresolved"]
    losses=Counter()
    for r in primary:
        if r["outcome"]=="lost":
            lo,hi=r["sampled_jump_brackets_ps"][-1]
            w=r["pulse_window_ps"]
            losses["after_return" if lo>=w else "by_return" if hi<=w else "bracket_straddles_return"]+=1
    return dict(schema_version=1, temperature_K=0, damping=.1, prep_and_recovery_field_T=4,
                lattice="triangular, periodic along both primitive vectors",
                coarse_fields_T=FIELDS, coarse_widths_ps=WIDTHS,
                coarse_completed=len(coarse), expected_coarse=len(FIELDS)*len(WIDTHS),
                n_total=len(rows), n_primary=len(primary), initial_sha256_by_lattice_size=hashes,
                observed_loss_timing_primary=dict(losses),
                outcomes=dict(Counter(r["outcome"] for r in primary)), observed_intervals=intervals,
                amplitude_intervals=amplitude,
                control_comparisons=controls, n_controls_matching=sum(c['baseline_outcome']==c['control_outcome'] for c in controls),
                max_preprojection_norm_error=max((r['max_preprojection_norm_error'] for r in diagnostics),default=0),
                max_energy_increase_fixed_field_meV=max((r['max_energy_increase_fixed_field_meV'] for r in diagnostics),default=0),
                runs=rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("checkpoint",type=Path)
    p.add_argument("summary",type=Path)
    p.add_argument("--csv",type=Path)
    args=p.parse_args()
    report=audit(parse(args.checkpoint))
    args.summary.write_text(json.dumps(report,separators=(",",":"),allow_nan=False)+"\n")
    if args.csv:
        columns=(*KEYS,"outcome","sampled_jump_brackets_ps","final_min_mz","max_preprojection_norm_error","max_energy_increase_fixed_field_meV","initial_sha256")
        with args.csv.open("w") as sink:
            w=csv.DictWriter(sink,columns,extrasaction='ignore')
            w.writeheader()
            w.writerows(report["runs"])
    for key in ("coarse_completed","n_total","n_primary","outcomes","n_controls_matching"):
        print(key,report[key])
    print(f"{len(report['observed_intervals'])} observed intervals; {len(report['control_comparisons'])} controls")


if __name__=="__main__":
    main()
