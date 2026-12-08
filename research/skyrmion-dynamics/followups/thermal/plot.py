"""Generate two publication figures with the same visual language as flight 2."""
import argparse
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

THEMES=dict(
    dark=dict(bg='#131820',ink='#eaf1f8',muted='#aebaca',chrome='#303c4b',early='#55c8e7',late='#f9b371'),
    light=dict(bg='#ffffff',ink='#202931',muted='#4a5b6b',chrome='#d7e0e8',early='#087794',late='#a85412'))

def setup(c):
    plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','figure.facecolor':c['bg'],
                         'axes.facecolor':c['bg'],'axes.edgecolor':c['chrome'],'axes.labelcolor':c['ink'],
                         'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold',
                         'text.color':c['ink'],'xtick.color':c['muted'],'ytick.color':c['muted'],
                         'grid.color':c['chrome'],'grid.linewidth':.7})

def write(fig,out,stem):
    for ext in ('svg','png'):
        meta={'Date':None} if ext=='svg' else None
        fig.savefig(out/f'{stem}.{ext}',dpi=230,metadata=meta)
    plt.close(fig)

def panels(data,c,out):
    fig,axes=plt.subplots(2,2,figsize=(10.5,7),sharey=True)
    fig.subplots_adjust(left=.1,right=.97,bottom=.12,top=.79,hspace=.47,wspace=.23)
    fig.text(.10,.93,'Heat shifts the field needed to lose winding',fontsize=21,weight='bold')
    fig.text(.10,.875,'Same periodic trajectories viewed at two observation windows',fontsize=11,color=c['muted'])
    legend=[Line2D([0],[0],color=c[v],marker=m,linewidth=1.4,label=l) for v,m,l in [('early','o','18 ps'),('late','D','36 ps')]]
    fig.legend(handles=legend,loc='upper right',bbox_to_anchor=(.968,.863),frameon=False,ncol=2,fontsize=10)
    for row,ax in zip(data['primary'],axes.flat):
        xpos=np.array([x['field_T'] for x in row['fields']])
        ax.axhline(.5,color=c['muted'],linewidth=.8,linestyle=(0,(3,4)),alpha=.8)
        ax.set_title(f"{row['temperature_K']} K",loc='left',fontsize=13,pad=11)
        ax.set_xticks(xpos,labels=[f'{v:g}' for v in xpos])
        ax.set_yticks([0,.25,.5,.75,1],labels=['0','25','50','75','100'])
        ax.grid(axis='y',zorder=0)
        for i,v,m,delta in [(0,'early','o',-.025),(1,'late','D',.025)]:
            pts=[x['windows'][i] for x in row['fields']]
            y=np.array([w['proportion'] for w in pts])
            iv=np.array([w['pointwise95'] for w in pts])
            ax.errorbar(xpos+delta,y,yerr=[y-iv[:,0],iv[:,1]-y],fmt=m,color=c[v],
                        ms=5,lw=1,capthick=1,capsize=3,zorder=3)
        ax.set_ylim(-.04,1.045);ax.set_xlim(xpos[0]-.14,xpos[-1]+.14)
    fig.supxlabel('Fixed perpendicular field (T)',fontsize=11,y=.058)
    fig.supylabel('Runs with confirmed winding loss (%)',fontsize=11,x=.027)
    fig.text(.97,.018,'Points: 40 independent runs per field and temperature · bars: pointwise 95% exact intervals',
             ha='right',color=c['muted'],fontsize=8.5)
    write(fig,out,'thermal-observation-windows')

def brackets(data,c,out):
    fig,ax=plt.subplots(figsize=(10.5,5.7))
    fig.subplots_adjust(left=.12,right=.96,bottom=.23,top=.76)
    fig.text(.12,.93,'Where does half the cohort unwind?',fontsize=21,weight='bold')
    fig.text(.12,.856,'Measured brackets, not a fitted boundary',fontsize=11,color=c['muted'])
    for row in data['primary']:
        t=row['temperature_K']
        for i,v,off in [(0,'early',-1.1),(1,'late',1.1)]:
            y=t+off
            for cell in row['fields']:
                w=cell['windows'][i];lo,hi=w['simultaneous95'];x=cell['field_T']
                mk='<' if hi<.5 else ('>' if lo>.5 else 'o')
                ax.plot(x,y,mk,mec=c[v],mfc=c[v] if mk!='o' else c['bg'],ms=6,zorder=3)
            br=row['brackets'][i]
            if br['resolved']:
                ax.plot([br['lower_T'],br['upper_T']],[y,y],color=c[v],alpha=.48,lw=5,zorder=1,
                        solid_capstyle='butt')
    ax.set_yticks([10,20,30,40])
    ax.set_xlim(5.05,7.95);ax.set_ylim(4,46)
    ax.grid(axis='y')
    ax.set_xlabel('Fixed perpendicular field (T)',labelpad=9)
    ax.set_ylabel('Bath temperature (K)',labelpad=10)
    legend=[Line2D([0],[0],color=c[v],lw=3,label=l) for v,l in [('early','18 ps'),('late','36 ps')]]
    legend += [Line2D([0],[0],color=c['muted'],marker=m,linestyle='none',mfc=c['bg'] if m=='o' else c['muted'],label=l)
               for m,l in [('<','below 50%'),('o','unresolved'),('>','above 50%')]]
    fig.legend(handles=legend,loc='lower center',bbox_to_anchor=(.53,.085),frameon=False,ncol=5,fontsize=9)
    fig.text(.96,.04,'95% simultaneous exact intervals over 32 endpoints',ha='right',color=c['muted'],fontsize=8.5)
    write(fig,out,'thermal-half-loss-brackets')

def timing(data,c,out):
    fig,ax=plt.subplots(figsize=(10.5,5.7))
    fig.subplots_adjust(left=.10,right=.97,bottom=.16,top=.74)
    fig.text(.10,.93,'Waiting longer can reveal later collapse',fontsize=21,weight='bold')
    cr=data['representative_curve']
    fig.text(.10,.857,f"{cr['temperature_K']} K and {cr['field_T']:g} T · same trajectories throughout",
             fontsize=11,color=c['muted'])
    t=np.array([r['time_ps'] for r in cr['counts']])
    y=np.array([r['fraction']*100 for r in cr['counts']])
    iv=np.array([r['pointwise95'] for r in cr['counts']])*100
    ax.fill_between(t,iv[:,0],iv[:,1],step='post',alpha=.16,color=c['early'],linewidth=0)
    ax.step(t,y,where='post',lw=2.2,color=c['early'])
    for w,v in [(18,'early'),(36,'late')]:
        j=int(np.argmin(np.abs(t-w)))
        ax.axvline(w,linestyle=(0,(3,4)),linewidth=1.,color=c[v],alpha=.85)
        ax.plot(t[j],y[j],'o',color=c[v],ms=7,zorder=3)
        k,n=cr['counts'][j]['k'],cr['counts'][j]['n']
        ax.annotate(f"{k}/{n} by {w} ps",(t[j],y[j]),xytext=(-7,-17),textcoords='offset points',
                    va='top',ha='right',color=c[v],weight='bold',fontsize=10)
    ax.set_xlim(0,37); ax.set_ylim(-1,101)
    ax.set_xticks([0,6,12,18,24,30,36])
    ax.set_yticks([0,25,50,75,100]);ax.grid(axis='y')
    ax.set_xlabel('Time since bath noise was switched on (ps)',labelpad=10)
    ax.set_ylabel('Runs with confirmed winding loss (%)',labelpad=10)
    fig.text(.97,.035,'Shading: pointwise 95% binomial intervals; not a simultaneous band',
             ha='right',color=c['muted'],fontsize=8.5)
    write(fig,out,'thermal-cumulative-onset-7T-20K')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dir',type=Path,default=Path(__file__).parent)
    a=p.parse_args()
    data=json.loads((a.dir/'summary.json').read_text())
    for name,col in THEMES.items():
        o=a.dir/name; o.mkdir(exist_ok=True)
        setup(col);panels(data,col,o);brackets(data,col,o);timing(data,col,o)
