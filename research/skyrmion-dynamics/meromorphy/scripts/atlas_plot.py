"""Re-render the previously audited stability atlas without refitting or changing data."""
from pathlib import Path
import csv,json,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt,rcParams,colors
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter
from scipy.interpolate import PchipInterpolator
from scipy.spatial import Delaunay
from . import atlas_model as draw
R=Path(__file__).resolve().parents[1]/"data/atlas"

def eligible(c):
    n=c.sum(axis=1)
    return np.sum(c[:,2]/n>.5)>=2 and np.any(draw.wilson(c[:,2],n)[0]>.5)
def observed_mix(out,cur,meta,dark=False,stack=False):
    fg,bg=('#edf1f6','#14171D') if dark else ('#18252b','#ffffff')
    cols=('#326b8e','#b9647c','#bf912e') if dark else ('#94c6e4','#d88c9f','#edc55f')
    rgb=np.array([colors.to_rgb(c) for c in (*cols,bg)])
    rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
      'font.size':6.6,'axes.labelsize':7,'axes.linewidth':.55,'pdf.fonttype':42,'svg.fonttype':'none'})
    if stack:
        F,axes=plt.subplots(4,1,figsize=(3.55,9),sharex=True,sharey=True,facecolor=bg)
        F.subplots_adjust(left=.16,right=.95,bottom=.105,top=.955,hspace=.28)
    else:
        F,axes=plt.subplots(2,2,figsize=(183/25.4,4.5),sharex=True,sharey=True,facecolor=bg)
        F.subplots_adjust(left=.084,right=.982,bottom=.135,top=.90,wspace=.13,hspace=.23)
    W=np.linspace(0,1.2,451); B=np.linspace(4,8,451);xx,yy=np.meshgrid(W,B)
    grid=np.column_stack((xx.ravel(),yy.ravel()))
    br=json.loads((R/'0K-knots.json').read_text())
    K=np.array(br['bulk']);E=np.array(br['edge'])
    for i,(t,ax) in enumerate(zip((0,20,40,60),axes.ravel())):
        ax.set(xlim=(0,1.2),ylim=(4,8),xticks=[0,.3,.6,.9,1.2],yticks=[4,5,6,7,8],facecolor=bg)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{x:g}'))
        ax.tick_params(colors=fg,length=2.5,width=.55,pad=2.5,labelleft=stack or i%2==0,labelbottom=stack and i==3 or not stack and i>=2)
        ax.text(0,1.053,'abcd'[i],transform=ax.transAxes,weight='bold',fontsize=8,color=fg)
        ax.text(.5,1.053,f'{t} K',transform=ax.transAxes,ha='center',weight='bold',fontsize=7,color=fg)
        for sp in ax.spines.values():sp.set_color(fg)
        if t==0:
            y=PchipInterpolator(K[:,0],K[:,1:].mean(axis=1))(W)
            bs=np.linspace(4,E[-1,0],451); xs=PchipInterpolator(E[:,0],E[:,1:].mean(axis=1))(bs)
            ax.fill_between(W,4,y,fc=cols[0],lw=0)
            ax.fill_between(W,y,8,fc=cols[1],lw=0)
            ax.fill_betweenx(bs,xs,1.2,fc=cols[2],lw=0)
            ax.plot(W,y,color=fg,lw=.82); ax.plot(xs,bs,color=fg,lw=.82)
            continue
        model,hull,c=cur[t]
        gp=draw.predict(grid,model)
        support=hull.find_simplex(grid)>=0
        # Use unconditional probabilities. The unassigned mass fades to
        # background; it is not renormalized into a false physical outcome.
        mixed=np.clip((gp@rgb),0,1)
        mixed[~support]=rgb[3]
        ax.imshow(mixed.reshape(*xx.shape,3),extent=(0,1.2,4,8),origin='lower',
                  aspect='auto',interpolation='bilinear',zorder=0)
        P=gp.reshape(*xx.shape,4)
        # Keep vector contours and show the same verified majority rule.
        for j in range(3):
            if j==2 and not eligible(c):continue
            if t==60 and (not np.any(draw.wilson(c[:,j],c.sum(axis=1))[0]>.5) or not np.any(c[:,j]/c.sum(axis=1)<.5)):continue
            z=np.ma.masked_where(~support.reshape(xx.shape),P[:,:,j])
            if z.min()<.5<z.max():
                ax.contour(xx,yy,z,levels=[.5],colors=[fg],linewidths=.74,linestyles=[(0,(3,1.7))])
    F.text(.04 if stack else .019,.54,'Peak perpendicular field (T)',color=fg,ha='center',va='center',rotation=90,fontsize=7)
    F.text(.55 if stack else .535,.067 if stack else .078,'Damping-like torque (T equivalent)',
           ha='center',va='center',fontsize=7,color=fg)
    handles=[Patch(fc=c,ec=fg,lw=.3,label=l) for c,l in zip(cols,('Skyrmion retained','Interior collapse','Edge escape'))]
    handles+=[Line2D([0],[0],color=fg,lw=.75,ls=(0,(3,1.7)),label='50% verified crossover')]
    F.legend(handles=handles,loc='lower center',bbox_to_anchor=(.53,.005 if stack else .015),ncols=2 if stack else 4,
             fontsize=6.45,frameon=False,labelcolor=fg,handlelength=1.15,columnspacing=1.25)
    dest=out/('stability-atlas-mobile' if stack else 'stability-atlas')
    for ext in (('png',) if stack else ('svg',) if dark else ('pdf','png','svg')):
        F.savefig(dest.with_suffix('.'+ext),dpi=450 if not stack else 320)
    plt.close(F)


def plot(out):
    plt.rcdefaults()
    summary=json.loads((R/'summary.json').read_text())
    meta=summary['metadata']
    rows={}
    for fn,key in [(R/'warm-labels.csv','after'),(R/'60K-labels.csv','final_outcome')]:
        for rec in csv.DictReader(fn.open()):
            k=(int(rec['temperature_K']),float(rec['torque_equiv_T']),float(rec['field_T']),int(rec['seed']))
            assert k not in rows
            rows[k]=rec[key]
    cur={}
    for t in (20,40,60):
        x,c=draw.aggregate(rows,t)
        cur[t]=(np.array(meta[str(t)]['pooled_coefficients']),Delaunay(x),c)
        print(t,len(x),c.sum(axis=0).tolist())
    assert cur[60][2].sum(axis=0).tolist()==[0,376,0,248]
    out.mkdir(parents=True,exist_ok=True)
    observed_mix(out,cur,meta,True,False)
    observed_mix(out,cur,meta,True,True)
