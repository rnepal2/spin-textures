"""Render genuine atomistic snapshots and timing diagnostics into the article's visual vocabulary."""
from pathlib import Path
import json, subprocess
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import beta
from scipy.spatial import Delaunay
import matplotlib.tri as mtri

P=Path(__file__).resolve().parents[1]/'data/movies'; M=Path(__import__('sys').argv[1])
M.mkdir(parents=True,exist_ok=True)
BG='#14171D'; PANEL='#1B222C'; INK='#EEF3FA'; MUTED='#B4C0D0'; GRID='#394657'; BLUE='#80C5F5'; RED='#F08A84'; ZERO='#303B4B'; GREEN='#6FDBBD'; ORANGE='#FFB477'
mpl=matplotlib
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'figure.facecolor':BG,'axes.facecolor':BG,'savefig.facecolor':BG,'text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':'#8493A8','xtick.color':MUTED,'ytick.color':MUTED,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False})
cm=LinearSegmentedColormap.from_list('mz',[RED,ZERO,BLUE])
records=[]
for g in [2.5,5]:
    d=np.load(P/f'field-gap-{g:g}.npz')
    records.append((d['rows'],d['spins'],g))
colors=[GREEN,ORANGE]
def line(ax,x,y,**k): ax.plot(x,y,**k)
def prep(ax): ax.grid(axis='y',color=GRID,alpha=.6,lw=.6); ax.set_axisbelow(True)
def save(fig,name):
    fig.savefig(M/(name+'.svg'),bbox_inches='tight',pad_inches=.12)
    fig.savefig(M/(name+'.png'),dpi=210,bbox_inches='tight',pad_inches=.12)
    plt.close(fig)

# Article movie: actual triangular sites and in-plane arrows, true simulated time.
j,i=np.indices((64,64)); x=(i-32-1/3+(j-32-1/3)/2)*.272; y=(j-32-1/3)*np.sqrt(3)/2*.272
sel=(abs(x)<3.25)&(abs(y)<3.25)
xx=x[sel]; yy=y[sel]
tri=mtri.Triangulation(xx,yy)
fig=plt.figure(figsize=(16,9),dpi=120)
fig.subplots_adjust(left=.065,right=.965,bottom=.10,top=.90,wspace=.23,hspace=.32)
gs=fig.add_gridspec(3,2,height_ratios=[7,.8,2.5])
axes=[fig.add_subplot(gs[0,0]),fig.add_subplot(gs[0,1])]; baxes=[fig.add_subplot(gs[1,0]),fig.add_subplot(gs[1,1])]; raxes=[fig.add_subplot(gs[2,0]),fig.add_subplot(gs[2,1])]

clock=fig.text(.5,.965,'',ha='center',color=INK,fontsize=24)

artists=[]
for k,(r,s,g) in enumerate(records):
    ax=axes[k]; ax.set_aspect('equal');ax.set_xlim(-3.05,3.05);ax.set_ylim(-3.05,3.05);ax.axis('off')
    a=s[0]
    dots=ax.scatter(xx,yy,c=a[:,2],cmap=cm,vmin=-1,vmax=1,s=50,edgecolors='#1b2531',linewidths=.35,zorder=1)
    qv=ax.quiver(xx,yy,a[:,0],a[:,1],angles='xy',scale_units='xy',scale=4.0,color=INK,width=.0043,headwidth=3.4,headlength=4.3,headaxislength=3.8,minlength=0,minshaft=1,zorder=2)
    ax.plot([-2.75,-1.75],[-2.75,-2.75],color=INK,lw=2.5); ax.text(-2.25,-2.58,'1 nm',ha='center',fontsize=11)
    ax.set_title(f'{g:g} ps gap',color=colors[k],fontsize=21,pad=11,fontweight='bold')
    qt=ax.text(.98,.05,'',transform=ax.transAxes,ha='right',fontsize=18,color=INK,bbox=dict(facecolor=BG,edgecolor='none',pad=6))
    flag=ax.text(.02,.95,'',transform=ax.transAxes,ha='left',va='top',color=colors[k],fontsize=13)
    ba=baxes[k];ba.set_xlim(0,12);ba.set_ylim(3.8,6.7);ba.step(r[:,0],r[:,1],where='post',color=colors[k],alpha=.65,lw=1.7);ba.set_yticks([4,6.5]);ba.set_ylabel('B (T)',fontsize=15);ba.tick_params(labelbottom=False)
    ra=raxes[k];ra.set_xlim(0,12);ra.set_ylim(-.02,1.65);ra.plot(r[:,0],r[:,4],color=colors[k],lw=2.4,alpha=.55);ra.set_xlabel('Time (ps)',fontsize=15);ra.set_ylabel('R (nm)',fontsize=15);prep(ra)
    bc=ba.axvline(0,color=INK,lw=1.4);rc=ra.axvline(0,color=INK,lw=1.4);rmark=ra.scatter([0],[r[0,4]],s=40,color=INK,zorder=10)
    artists.append((dots,qv,qt,flag,bc,rc,rmark))
fps=24
timeline=np.r_[np.linspace(0,12,241),np.repeat(12.,24)]
filename=M/'pulse-timing.mp4'
proc=subprocess.Popen(['ffmpeg','-y','-loglevel','error','-f','rawvideo','-pix_fmt','rgba','-s','1920x1080','-r',str(fps),'-i','-','-an','-c:v','libx264','-crf','19','-pix_fmt','yuv420p','-movflags','+faststart',str(filename)],stdin=subprocess.PIPE)
for frame_index,time in enumerate(timeline):
    clock.set_text(f't = {time:05.2f} ps')
    for k,((r,s,g),art) in enumerate(zip(records,artists)):
        ix=np.argmin(abs(r[:,0]-time));a=s[min(frame_index,240)];q=r[ix,2];dots,qu,qt,flag,bc,rc,rm=art
        dots.set_array(a[:,2]);qu.set_UVC(a[:,0],a[:,1]);qt.set_text(f'Q = {q:.0f}' if abs(q)>.1 else 'Q = 0')
        flag.set_text('')
        bc.set_xdata([time,time]);rc.set_xdata([time,time]);rm.set_offsets([[time,r[ix,4]]])
    fig.canvas.draw();proc.stdin.write(fig.canvas.buffer_rgba())
proc.stdin.close();assert proc.wait()==0
plt.close(fig)
print(filename,filename.stat().st_size)
