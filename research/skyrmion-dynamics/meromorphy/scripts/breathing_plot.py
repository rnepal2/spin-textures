from pathlib import Path
from collections import Counter
import json,numpy as np
from scipy.signal import find_peaks
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import zipfile

def plot(out):
    plt.rcdefaults()
    archive=Path(__file__).resolve().parents[1]/"data/trajectory-evidence.zip"
    with zipfile.ZipFile(archive) as z:
        read=lambda path:[json.loads(l) for l in z.read(path).decode().splitlines()]
        rs=read("revision6/data/long.jsonl");base=read("revision3/data/field.jsonl")
    M=out; M.mkdir(parents=True,exist_ok=True)
    # The pre-second-pulse part of the 30 ps gap trajectory is exactly the one-pulse evolution.
    r=next(r for r in rs if r['peak_T']==7.25 and r['gap_ps']==30)
    a=np.array(r['rows']);a=a[a[:,0]<=31.4+1e-9];gap=a[:,0]-1.4;v=a[:,4]
    peaks=find_peaks(v,prominence=.03)[0];print('first-only radius maxima, gap after first pulse (ps):',gap[peaks])
    data={r['gap_ps']:r['outcome'] for r in base+rs if r['peak_T']==7.25}
    sel=[0,2.5,5,8,10,12,14,16,20,30]
    BG='#14171D';INK='#EEF3FA';MUTED='#B4C0D0';BLUE='#83c7e8';ROSE='#f299ab'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':13,'figure.facecolor':BG,'axes.facecolor':BG,'savefig.facecolor':BG,'text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':MUTED,'xtick.color':MUTED,'ytick.color':MUTED,'svg.fonttype':'none','legend.frameon':False})
    fig,ax=plt.subplots(figsize=(6.2,3.7));ax.plot(gap,v,color=INK,lw=1.8,label='Radius after first pulse')
    for g in sel:
     outcome=data[g];y=np.interp(g,gap,v);c=ROSE if outcome=='lost' else BLUE
     ax.scatter([g],[y],s=58,facecolors=c,edgecolors=BG,lw=.7,zorder=4)
    ax.set(xlim=(-.45,30.45),ylim=(.38,1.75),xlabel='Gap after first pulse (ps)',ylabel='Effective radius (nm)')
    fig.subplots_adjust(left=.15,right=.97,bottom=.20,top=.96)
    for ext in ['png','svg']:fig.savefig(M/f'breathing-delay-windows.{ext}',dpi=180,bbox_inches='tight',pad_inches=.14)
    plt.close(fig)
