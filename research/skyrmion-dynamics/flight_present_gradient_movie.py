"""Render saved periodic-bath centroid traces without interpolating spin dynamics."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

from research_palette import apply_mpl


def observed(path):
    record = json.loads(path.read_text())
    coarse = next(r for r in record["cohorts"] if r["dt_ps"] == .002)
    data = np.array([[run["trace"] for run in triplet["runs"]]
                     for triplet in coarse["triplets"]], dtype=float)
    columns = record["trace_columns"]
    idx = [columns.index(k) for k in ("x_nm", "y_nm", "Q")]
    if not np.all(np.isfinite(data[..., idx])):
        raise ValueError("Only complete tracked ensembles can be shown in this movie.")
    picked = data[..., idx]
    if not np.all(np.abs(picked[..., 2]+1) < .01):
        raise ValueError("This replay labels all samples as Q near minus one.")
    return record, picked


def render(path, out, theme="dark"):
    d, raw = observed(path)
    c = apply_mpl(theme)
    mean = raw.mean(axis=0)
    fig = plt.figure(figsize=(12.8,7.2), facecolor=c["bg"])
    grid = fig.add_gridspec(1,3,left=.11,right=.94,bottom=.16,top=.72,wspace=.29)
    t_header = fig.text(.11,.778,"",size=16,weight="bold",color=c["ink"])
    fig.text(.11,.912,"Reverse the temperature gradient, reverse the drift",
             size=25,weight="bold",color=c["ink"])
    fig.text(.11,.859,
             f"{raw.shape[0]} paired seeds, {d['shape'][0]} × {d['shape'][1]} periodic, "
             f"{d['field_T']:g} T, {d['mean_T_K']:g} K mean, "
             f"{d['initial_gradient_magnitude_K_per_nm']:.2f} K/nm initial gradient",
             size=11,color=c["muted"])
    fig.text(.11,.058,"Center displacements from saved samples. All shown runs retained winding.",
             size=10,color=c["muted"])
    labels=["Hotter toward −y","Uniform bath","Hotter toward +y"]
    colors=[c["spin_up"],c["muted"],c["collapse"]]
    max_x,max_y=np.max(np.abs(raw[..., :2]),axis=(0,1,2))
    x_bound=max(1.3,np.ceil(max_x*2)/2+.15)
    y_bound=max(1.6,np.ceil(max_y*2)/2+.15)
    cmap=LinearSegmentedColormap.from_list('T',[c['spin_up'],c['panel'],c['spin_down']])
    lines=[]
    dots=[]
    faint=[]
    amps=d["bath_amplitudes_K"]
    for k in range(3):
        ax=fig.add_subplot(grid[k])
        ax.set_title(labels[k],loc='left',pad=8,size=12,weight='bold',color=colors[k])
        ax.set(xlim=(-x_bound,x_bound),ylim=(-y_bound,y_bound),xlabel="Δx (nm)")
        if k == 0:
            ax.set_ylabel("Δy along gradient (nm)")
        else:
            ax.tick_params(labelleft=False)
        ax.set_aspect('equal',adjustable='box')
        z=amps[k]*np.sin(2*np.pi*np.linspace(-y_bound,y_bound,201)/d["bath_period_nm"])
        ax.imshow(z[:,None],extent=(-x_bound,x_bound,-y_bound,y_bound),origin='lower',
                  cmap=cmap,vmin=-max(map(abs,amps)),vmax=max(map(abs,amps)),alpha=.28,
                  interpolation='bilinear',aspect='auto',zorder=0)
        ax.axhline(0,color=c["axis"],lw=.55,alpha=.65)
        ax.axvline(0,color=c["axis"],lw=.55,alpha=.65)
        ax.grid(True,lw=.45,alpha=.40)
        ax.spines[['top','right']].set_visible(False)
        group=[]
        for _ in raw:
            line,=ax.plot([],[],color=colors[k],alpha=.25,lw=.65)
            group.append(line)
        line,=ax.plot([],[],lw=2.3,color=colors[k])
        dot,=ax.plot([],[],marker='o',ms=5.2,mec=c["bg"],mew=.55,color=colors[k])
        faint.append(group);lines.append(line);dots.append(dot)
    positions=[0]*16 + [j for j in range(raw.shape[2]) for _ in range(5)] + [raw.shape[2]-1]*30
    writer=FFMpegWriter(fps=24,codec='libx264',extra_args=['-pix_fmt','yuv420p','-crf','17','-movflags','+faststart'])
    with writer.saving(fig,str(out),dpi=150):
        for j in positions:
            t_header.set_text(f"t = {j*d['cadence_ps']:.1f} ps     Q ≈ −1")
            for k in range(3):
                for i,line in enumerate(faint[k]):
                    line.set_data(raw[i,k,:j+1,0],raw[i,k,:j+1,1])
                lines[k].set_data(mean[k,:j+1,0],mean[k,:j+1,1])
                dots[k].set_data([mean[k,j,0]],[mean[k,j,1]])
            writer.grab_frame(facecolor=c['bg'])
    plt.close(fig)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--theme",choices=("dark","light"),default="dark")
    a=p.parse_args()
    render(a.data,a.output,a.theme)
