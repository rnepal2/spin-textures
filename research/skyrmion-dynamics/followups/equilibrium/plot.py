"""Plot measured candidate energies; rejected states are never declared phases."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

D=Path(__file__).resolve().parent

def load():
    out=[]
    for f in sorted((D/'runs').glob('*.json')):
        out.append((f.stem,json.loads(f.read_text())))
    return out


def plot(theme):
    dark=theme=='dark'
    bg,ink,dim,grid=('#101720','#edf5ff','#a6b6ca','#304055') if dark else ('#fcfcfd','#112337','#445a70','#d9e1e9')
    col1,col2,col3=('#6ee2cd','#ffc873','#c4a4ff') if dark else ('#056b67','#a04e00','#633eb4')
    plt.rcParams.update({'figure.facecolor':bg,'axes.facecolor':bg,'text.color':ink,'axes.labelcolor':ink,
                          'xtick.color':ink,'ytick.color':ink,'axes.edgecolor':grid,'font.family':'DejaVu Sans',
                          'svg.fonttype':'none'})
    fig,axs=plt.subplots(1,2,figsize=(12,5))
    fig.subplots_adjust(left=.095,right=.97,bottom=.20,top=.79,wspace=.40)
    fig.text(.085,.94,'Which texture has the lowest energy?',color=ink,fontsize=22,weight='bold')
    fig.text(.087,.864,'Pure Rashba continuum model · zero temperature · easy-plane anisotropy a = 1.50',color=dim,fontsize=11)
    left,right=axs
    rows=load()
    one=json.loads((D/'one_dim_guarded.json').read_text())
    hx=[p['h'] for p in one]
    fm={p['h']:p['uniform']['energy'] for p in one}
    left.plot(hx,[1000*(min(x['rows'][-1]['energy'] for x in p['unrestricted_profiles'].values() if x['accepted'])-fm[p['h']]) for p in one],color=col1,marker='o',label='Relaxed 1D')
    left.axhline(0,color=dim,lw=1,ls='--',label='Uniform')
    for label,col,marker in [('SC',col2,'s'),('SkX',col3,'^')]:
        for name,row in rows:
            if row['kind']!=label or not name.startswith('h_'): continue
            point=row['rows'][-1];
            if not row['accepted']: continue
            r,=left.plot(row['h'],1000*(point['energy']-fm[row['h']]),ls='',marker=marker,mfc=col if row['accepted'] else bg,mec=col,markersize=7)
        left.plot([],[],ls='',marker=marker,mfc=col,mec=col,markersize=7,label=f'{label} seed')
        for name,row in rows:
            if row['kind']!=label or row['h']!=1.4 or not name.startswith(('h_','refine_')):continue
            sel=[x for x in row['rows'] if x['n']>=25]
            right.plot([x['n'] for x in sel],[1000*(x['energy']-fm[1.4]) for x in sel],color=col,alpha=.85 if name.startswith('refine_') else .4,marker=marker,mfc=bg,lw=1.1)
            if name.startswith('refine_'):
                right.scatter([x['n'] for x in sel],[1000*(x['offgrid_energy']-fm[1.4]) for x in sel],color=col,s=14,marker='x')
    if (D/'dealias-SkX25.json').is_file():
        z=json.loads((D/'dealias-SkX25.json').read_text())
        right.scatter(z['quad'],1000*(z['energy']-fm[1.4]),marker='D',s=40,facecolor=col2,edgecolor=bg,zorder=5,label='Square packing from SkX start')
    right.axhline(left.lines[0].get_ydata()[2],lw=1,ls='--',color=col1,label='Relaxed 1D')
    right.set_title('B   |   Grid refinement at h = 1.40',loc='left',color=ink,fontsize=12,weight='bold',pad=13)
    left.set_title('A   |   Field cut at fixed anisotropy',loc='left',color=ink,fontsize=12,weight='bold',pad=13)
    left.set_xlabel(r'Normalized field $h = HJ/D^2$');left.set_ylabel('Energy relative to uniform (×1000)')
    right.set_xlabel('Fourier grid points per side');right.set_ylabel('Energy relative to uniform (×1000)')
    right.xaxis.set_major_locator(MaxNLocator(integer=True))
    for ax in axs:
        ax.grid(color=grid,lw=.7,alpha=.7);ax.set_axisbelow(True);ax.spines[['top','right']].set_visible(False)
    right.legend(frameon=False,labelcolor=ink,fontsize=8,loc='lower right')
    leg=left.legend(frameon=False,labelcolor=ink,fontsize=8,loc='best')
    fig.text(.095,.060,'Field cut includes passing candidates only. On the right, crosses re-evaluate the same texture on a finer grid, and the diamond shows oversampled relaxation.',color=dim,fontsize=9)
    d=D/theme;d.mkdir(exist_ok=True)
    for ext in ('svg','png'):fig.savefig(d/f'Rashba-Fig5-equilibrium-cut.{ext}',dpi=210,facecolor=bg)
    plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--theme',choices=('dark','light'),default='dark');plot(p.parse_args().theme)
