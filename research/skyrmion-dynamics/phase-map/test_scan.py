"""Fast guards on new oversampled solver and measured-only boundary extraction."""
import numpy as np
from analyze import summarize, segments
from scan import fg, AffineCell, stats

def test_gradient():
    a,h,n=.8,.6,9
    p=AffineCell(n,'SC','rashba')
    c=AffineCell(2*n+1,'SC','rashba')
    x=p.seed(-1.35).ravel()
    rng=np.random.default_rng(12)
    direction=rng.normal(size=x.shape); direction/=np.linalg.norm(direction)
    epsilon=1e-5
    w=(fg(x+epsilon*direction,n,c,a,h)[0]-fg(x-epsilon*direction,n,c,a,h)[0])/(2*epsilon)
    assert abs(w-fg(x,n,c,a,h)[1] @ direction)<1e-8

def test_uniform_energy():
    n=17;a,h=1.5,2.4
    z=-h/(2*a)
    m=np.tile([np.sqrt(1-z*z),0,z],(n,n,1))
    c=AffineCell(n,'SC','rashba')
    s=stats(m,c,a,h)
    assert s['family']=='uniform'
    assert abs(s['f'] -(a*z*z+h*z))<5e-15

def test_unresolved_gate_and_boundary():
    a=.75
    def row(h, vals):
        u,sp,tri=vals
        return dict(a=a,h=h,uniform=dict(f=u,family='uniform'),
                    one=[dict(f=sp,family='spiral',accepted=True)],
                    two=[dict(f=tri,family='triangular',accepted=True)])
    p={ (a,.2):summarize(row(.2,(0,-.06,-.05))),
        (a,.23):summarize(row(.23,(0,-.05,-.06)))}
    assert len(segments(p)[0])==1
    p[a,.22]=summarize(row(.22,(0,-.055,-.055)))
    assert p[a,.22]['family']=='unresolved'
    assert not segments(p)[0]

if __name__=='__main__':
    test_gradient();test_uniform_energy();test_unresolved_gate_and_boundary()
    print('Three solver and boundary checks passed.')
