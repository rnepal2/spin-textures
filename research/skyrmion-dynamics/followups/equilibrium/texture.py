"""Render the independent square-from-SkX spatial outcome at the Fig. 5 point."""
import argparse,json
from pathlib import Path
import numpy as np, matplotlib.pyplot as plt
D=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('--theme',choices=('dark','light'),default='dark');a=p.parse_args()
dark=a.theme=='dark'; bg,ink,dim=('#101720','#edf5ff','#a6b6ca') if dark else ('#fcfcfd','#112337','#445a70')
s0=np.load(D/'runs'/'refine_1.40_square_from_hex-n65.npz')['s']
r=json.loads((D/'runs'/'refine_1.40_square_from_hex.json').read_text())['rows'][-1]
n=s0.shape[0]; cell=np.array(r['real_cell_columns'])
uv=(np.arange(n)+.5)/n
u,v=np.meshgrid(uv,uv)
s=s0.copy(); pts=np.stack([u-.5,v-.5],axis=0)
x,y=np.einsum('ij,j...->i...',cell,pts)
fig,ax=plt.subplots(figsize=(7.8,6.6),facecolor=bg)
fig.subplots_adjust(left=.09,right=.91,bottom=.13,top=.78)
fig.text(.08,.941,'From a triangular seed to square packing',fontsize=17,weight='bold',color=ink)
fig.text(.08,.891,'Pure Rashba continuum · Fig. 5 parameters · two-charge supercell',fontsize=10,color=dim)
ax.set_facecolor(bg)
mesh=ax.pcolormesh(x,y,s[...,2],vmin=-1,vmax=1,cmap='RdBu_r',shading='nearest')
i=slice(2,None,4)
ax.quiver(x[i,i],y[i,i],s[i,i,0],s[i,i,1],angles='xy',scale_units='xy',scale=1.7,color='#151a20',width=.0036)
ax.set_aspect('equal');ax.tick_params(colors=dim)
ax.set_xlabel('x / (J/D)',color=dim);ax.set_ylabel('y / (J/D)',color=dim)
for spine in ax.spines.values():spine.set_visible(False)
cb=fig.colorbar(mesh,ax=ax,shrink=.72,pad=.025);cb.outline.set_visible(False)
cb.set_label(r'out-of-plane spin $n_z$',color=dim);cb.ax.tick_params(colors=dim)
fig.text(.09,.045,'Packing diagnosed by two equal, orthogonal reciprocal-wave pairs.',color=dim,fontsize=9)
out=D/a.theme;out.mkdir(exist_ok=True)
for ext in ('svg','png'):fig.savefig(out/f'Rashba-Fig5-square-candidate.{ext}',dpi=210)
plt.close(fig)
