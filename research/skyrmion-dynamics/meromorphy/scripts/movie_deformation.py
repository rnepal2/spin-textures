import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from pathlib import Path
from src.atomistic import TriangularLattice
import subprocess
P=Path(__file__).resolve().parents[1]; M=Path(__import__("sys").argv[1]); M.mkdir(parents=True,exist_ok=True)
n=48;L=TriangularLattice(n,n,True)
j,i=np.indices((n,n)); x=(i-n/2-1/3+(j-n/2-1/3)/2)*.272;y=(j-n/2-1/3)*np.sqrt(3)/2*.272; sel=(abs(x)<3.5)&(abs(y)<3.5)
BG='#14171D';INK='#EEF3FA';MUTED='#B4C0D0'
cm=LinearSegmentedColormap.from_list('mz',['#F08A84','#303B4B','#80C5F5'])
def texture(l):
    # Area-preserving ellipse and helicity rotation, compact support, uniform boundary.
    f=np.exp(.47*l); X=(x-.35*l)/f;Y=(y+.18*l)*f;r=np.hypot(X,Y);phi=np.arctan2(Y,X)+np.pi+0.55*l
    u=np.clip(r/2.0,0,1);theta=np.pi*(1-3*u*u+2*u*u*u)
    return np.stack([np.sin(theta)*np.cos(phi),np.sin(theta)*np.sin(phi),np.cos(theta)],axis=-1)
def draw(ax,s):
    a=s[sel]; ax.set_aspect('equal');ax.set_xlim(-3.4,3.4);ax.set_ylim(-3.4,3.4);ax.axis('off')
    d=ax.scatter(x[sel],y[sel],c=a[:,2],vmin=-1,vmax=1,cmap=cm,s=38,linewidths=.3,edgecolors='#202a34')
    q=ax.quiver(x[sel],y[sel],a[:,0],a[:,1],color=INK,angles='xy',scale_units='xy',scale=4.5,width=.0038,headwidth=3.4,headlength=4.2,minlength=0)
    ax.plot([-3,-2],[-3,-3],lw=2,color=INK);ax.text(-2.5,-2.78,'1 nm',ha='center',color=INK,fontsize=10)
    return d,q
plt.rcParams.update({'font.family':'DejaVu Sans','figure.facecolor':BG,'axes.facecolor':BG,'savefig.facecolor':BG,'text.color':INK,'svg.fonttype':'none'})
fig,axs=plt.subplots(1,3,figsize=(10,3.7))
for ax,l,lab in zip(axs,[0,.5,1],['Circular','Stretched','Stretched + shifted']):
    s=texture(l); q=L.charge(s);assert abs(q+1)<1e-8
    draw(ax,s);ax.set_title(lab,fontsize=14,pad=9);ax.text(.5,.02,f'Q = {q:.0f}',ha='center',transform=ax.transAxes,fontsize=14,weight='bold')
fig.subplots_adjust(left=.01,right=.99,top=.90,bottom=.03,wspace=.02)
fig.savefig(M/'smooth-deformation.svg',bbox_inches='tight',pad_inches=.08);fig.savefig(M/'smooth-deformation.png',dpi=220,bbox_inches='tight',pad_inches=.08);plt.close(fig)
fig,ax=plt.subplots(figsize=(9,7),dpi=120)
fig.subplots_adjust(left=.06,right=.94,bottom=.08,top=.98)
s=texture(0);d,q=draw(ax,s)
label=fig.text(.5,.04,'',ha='center',fontsize=18,weight='bold')
proc=subprocess.Popen(['ffmpeg','-y','-loglevel','error','-f','rawvideo','-pix_fmt','rgba','-s','1080x840','-r','24','-i','-','-an','-c:v','libx264','-crf','20','-pix_fmt','yuv420p','-movflags','+faststart',str(M/'smooth-deformation.mp4')],stdin=subprocess.PIPE)
for angle in np.linspace(0,2*np.pi,120):
    l=(1-np.cos(angle))/2;s=texture(l);qnum=L.charge(s);assert abs(qnum+1)<1e-8
    a=s[sel];d.set_array(a[:,2]);q.set_UVC(a[:,0],a[:,1]);label.set_text(f'Q = {qnum:.0f}')
    fig.canvas.draw();proc.stdin.write(fig.canvas.buffer_rgba())
proc.stdin.close();assert proc.wait()==0
