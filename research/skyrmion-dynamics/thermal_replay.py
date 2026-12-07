"""Render two seeded thermal trajectories at a shared temperature and timestep."""
import argparse
from pathlib import Path
import tempfile

import numpy as np
from scipy.ndimage import map_coordinates

from field_gate import MAT
from src.atomistic import TriangularLattice
from thermal_gate import build, evolve, relaxed


def replay(output, seed, temperature, fields=(4., 8.), n=48, duration=12., cadence=.06, theme="dark"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FFMpegWriter
    from matplotlib.colors import LinearSegmentedColormap
    from research_palette import palette

    colors = palette(theme)

    L = TriangularLattice(n,n,True)
    with tempfile.TemporaryDirectory() as d:
        engine=Path(d)/"heun"
        build(engine)
        paths=[evolve(engine,relaxed(n,f)[0],field=f,temperature=temperature,dt=.001,
                      horizon=duration,cadence=cadence,rng_seed=seed) for f in fields]
    # Cartesian view of one period. The periodic grid retains bonds across the crop.
    w=MAT.spacing_nm*n
    h=w*np.sqrt(3)/2
    y,x=np.meshgrid(np.linspace(0,h,400,endpoint=False),
                    np.linspace(w/4,5*w/4,460,endpoint=False),indexing="ij")
    j=y/(MAT.spacing_nm*np.sqrt(3)/2)
    i=x/MAT.spacing_nm-j/2
    def pix(fr): return map_coordinates(fr[:,:,2],(j,i),order=1,mode="grid-wrap")
    q=np.array([[L.charge(fr) for fr in path] for path in paths])
    print("first sampled net charge loss (unconfirmed, ps)", [
        next((round(k*cadence,4) for k,v in enumerate(row) if abs(v)<.5),None) for row in q
    ],flush=True)

    plt.rcParams.update({"font.family":"DejaVu Sans","text.color":colors["ink"]})
    fig, ax=plt.subplots(1,2,figsize=(16,9),facecolor=colors["bg"])
    fig.subplots_adjust(left=.085,right=.915,top=.86,bottom=.13,wspace=.075)
    fig.text(.085,.93,f"Same thermal noise · different static field",size=21,weight="bold")
    fig.text(.085,.891,f"{temperature:g} K   /   One seeded trajectory per field   /   Periodic monolayer",
             size=11,color=colors["muted"])
    cmap=LinearSegmentedColormap.from_list("mz",[colors[k] for k in ("spin_down","spin_zero","spin_up")])
    images=[]; labels=[]
    for panel, path, field in zip(ax, paths, fields):
        panel.set_axis_off()
        images.append(panel.imshow(pix(path[0]),origin="lower",cmap=cmap,vmin=-1,vmax=1,
                                   extent=(0,w,0,h),interpolation="nearest"))
        panel.set_title(f"{field:g} T",loc="left",fontsize=16,weight="bold",color=colors["ink"],pad=9)
        labels.append(panel.text(.03,.04,"",transform=panel.transAxes,size=16,weight="bold",
                                 color=colors["ink"],bbox={"facecolor":colors["panel"],"alpha":.9,"pad":8,"lw":0}))
    footer=fig.text(.085,.109,"",size=13,color=colors["muted"])
    writer=FFMpegWriter(fps=30,bitrate=14000,codec="h264",
                       extra_args=["-pix_fmt","yuv420p","-movflags","+faststart"])
    with writer.saving(fig,str(output),dpi=160):
        for k in range(len(paths[0])):
            for row,img,label,spins in zip(q,images,labels,paths):
                img.set_data(pix(spins[k]))
                label.set_text(f"Q = {int(round(row[k])):d}")
            footer.set_text(f"Elapsed simulation time  {k*cadence:05.2f} ps"
                            "    •    Out-of-plane spin: red −1, blue +1")
            writer.grab_frame()
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--seed",type=int,default=109711)
    p.add_argument("--theme",choices=("dark","light"),default="dark")
    p.add_argument("--temperature",type=float,default=20.)
    args=p.parse_args()
    replay(args.output,args.seed,args.temperature,theme=args.theme)
