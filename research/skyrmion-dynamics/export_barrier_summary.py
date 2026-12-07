"""Export only audited, matched strip saddles to the web app."""
import argparse
import json
from pathlib import Path


def verify(audit):
    rows, k = audit['rows'], audit['image_climbing']
    evals = audit['saddle_lowest_eigenvalues_meV']
    assert 0 < k < len(rows)-1
    assert rows[k]['E_minus_metastable_meV'] == max(r['E_minus_metastable_meV'] for r in rows)
    assert audit['band_force_reported_meV'] < 3.1e-6
    assert audit['saddle_max_residual_meV'] < 3e-6
    # Treat |lambda| < 1e-5 as near-flat in this finite-precision audit.
    assert evals[0] < -1e-2 and evals[1] > -1e-5 and evals[2] > 1e-2
    assert audit['metastable_lowest_eigenvalues_meV'][0] > -1e-5
    assert audit['background_lowest_eigenvalue_meV'] > 0
    for expected, reached in zip(sorted([rows[0], rows[-1]], key=lambda r: r['Q']),
                                 sorted(audit['downhill'], key=lambda r: r['Q'])):
        assert abs(expected['Q']-reached['Q']) < 1e-4
        assert abs(expected['E_minus_metastable_meV']-reached['E_minus_metastable_meV']) < 2e-4
        assert reached['max_tangent_meV'] < 3e-6
    events = audit['sampled_geodesic_charge_branch_crossings']
    assert len(events) == (0 if audit['route'] == 'edge' else 1)
    return rows[k]['E_minus_metastable_meV']


def export(bulk, edge):
    bulk, edge = [json.loads(p.read_text()) for p in (bulk, edge)]
    keys = ('nx', 'ny', 'B_T', 'images', 'engine_revision')
    assert all(bulk[k] == edge[k] for k in keys)
    assert bulk['route'] == 'strip_bulk' and edge['route'] == 'edge'
    for k in (0, -1):
        for key in ('E_minus_metastable_meV', 'Q'):
            assert abs(bulk['rows'][k][key]-edge['rows'][k][key]) < 1e-7
    return dict({k: bulk[k] for k in keys}, routes=[
        dict(route=audit['route'], barrier_meV=round(verify(audit), 4),
             images=[[round(r['path_fraction'], 6), round(r['E_minus_metastable_meV'], 5),
                      round(r['Q'], 6)] for r in audit['rows']])
        for audit in (bulk, edge)
    ])


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('bulk', type=Path)
    cli.add_argument('edge', type=Path)
    cli.add_argument('output', type=Path)
    args = cli.parse_args()
    args.output.write_text(json.dumps(export(args.bulk, args.edge), indent=2)+'\n')
