"""Plot matched bath shapes, time-resolved odd drift, and terminal contrasts."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from thermal_gate import MAT
from research_palette import palette as research_palette

def palette(mode):
    c=research_palette(mode)
    return c['bg'],c['ink'],c['muted'],c['grid'],(c['density_negative'],c['collapse'],c['density_positive'])

def plot(d, output, mode):
    bg,fg,muted,grid,colors=palette(mode)
    rc={'font.family':'DejaVu Sans','axes.facecolor':bg,'figure.facecolor':bg,'savefig.facecolor':bg,
          'axes.edgecolor':grid,'axes.labelcolor':fg,'xtick.color':muted,'ytick.color':muted,'text.color':fg,'grid.color':grid,
          'grid.alpha':.72,'svg.fonttype':'none'}
    with plt.rc_context(rc):
        fig,ax=plt.subplots(2,2,figsize=(10.8,7.1))
        fig.subplots_adjust(left=.09,right=.968,bottom=.15,top=.83,wspace=.30,hspace=.43)
        fig.text(.083,.949,'THERMAL TRANSPORT  /  PERIODIC LATTICE CONTROL',color=muted,fontsize=10,weight='bold')
        fig.text(.083,.887,'A thermal gradient biases skyrmion motion',weight='bold',fontsize=22)
        groups=[('36² / short wavelength', d['groups']['36']['0.002/36']),
                ('72² / short wavelength', d['groups']['72']['0.002/36']),
                ('72² / long wavelength', d['groups']['72']['0.002/72'])]
        spatial=ax[0,0]
        y=np.linspace(-4,4,401)
        lam=36*MAT.spacing_nm*np.sqrt(3)/2
        spatial.plot(y, 25+3*np.sin(2*np.pi*y/lam),color=colors[0],lw=2,label=f'short: {lam:.2f} nm')
        spatial.plot(y, 25+6*np.sin(2*np.pi*y/(2*lam)),color=colors[2],lw=2,label=f'long: {2*lam:.2f} nm')
        spatial.plot(y,25+0*y,color=muted,lw=1.3,ls='--',label='uniform / mean')
        spatial.set(xlabel='Distance along gradient from start (nm)',ylabel='Local bath temperature (K)')
        spatial.legend(loc='upper left',frameon=False,fontsize=8)
        td=ax[0,1]
        for (label,r),c,style in zip(groups, colors, ('-','--','-')):
            p=np.array(r['odd'])[:,1]
            td.fill_between(r['time_ps'],p[:,1],p[:,2],color=c,alpha=.11,linewidth=0)
            td.plot(r['time_ps'],p[:,0],style,lw=2,color=c,label=label)
        td.set(xlabel='Elapsed time (ps)',ylabel='Direction-odd Δy (nm)')
        td.legend(loc='upper left',frameon=False,fontsize=8)
        for j,b in enumerate(ax[1]):
            if j==0:
                s=groups[1][1]['by_bath']
                for i,(brief,k,c) in enumerate([('Forward','forward',colors[1]),('Uniform','uniform',muted),('Reverse','reverse',colors[0])]):
                    m,lo,hi=s[k][-1][1]
                    b.errorbar(m,i,xerr=[[m-lo],[hi-m]],fmt='o',ms=6,capsize=3,color=c)
                b.set_yticks(range(3),labels=['Forward','Uniform','Reverse']);b.set(xlabel='Displacement along gradient Δy (nm)')
                b.set_ylim(2.5,-.5)
            else:
                for i,(_,g) in enumerate(groups):
                    for comp,c,sym,off in zip([1,0],[colors[1],colors[2]],['o','s'],[-.085,.085]):
                        m,lo,hi=g['odd'][-1][comp]
                        b.errorbar(m,i+off,xerr=[[m-lo],[hi-m]],fmt=sym,ms=5,capsize=3,color=c,label=('Along','Across')[comp==0] if i==0 else None)
                b.set_yticks(range(3),labels=['36² / short','72² / short','72² / long']);b.set(xlabel='Direction-odd displacement (nm)')
                b.set_ylim(2.52,-.65)
                b.legend(loc='upper right',ncol=2,frameon=False,fontsize=8,borderaxespad=.18)
            b.axvline(0,color=muted,ls=':',lw=1)
        for a,title in zip(ax.flat,['A   Same initial slope, distinct profile','B   Warmward drift builds over time',
                    'C   72², fixed profile: 40 ps by bath','D   Longitudinal vs. transverse at 40 ps']):
            a.set_title(title,loc='left',weight='bold',fontsize=11,pad=8)
            a.grid(axis='x',zorder=0)
            a.spines[['top','right']].set_visible(False)
            a.xaxis.set_major_locator(MaxNLocator(6))
        fig.text(.083,.069,'4 T bias   ·   25 K spatial mean   ·   2.22 K/nm initial slope   ·   paired seeds (n = 20 or 16)',color=muted,fontsize=9)
        fig.text(.083,.039,'Whole-box centroid. Direction-odd = (forward − reverse)/2. Pointwise 95% intervals across seed pairs.',color=muted,fontsize=8.3)
        for ext in ('png','svg'):
            fig.savefig(output.with_suffix('.'+ext),dpi=220)
        plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('data_dir',type=Path); a=p.parse_args().data_dir
    d=json.loads((a/'gradient-comparison.json').read_text())
    for mode in ('dark','light'):
        plot(d,a/f'thermal-gradient-control-{mode}',mode)
