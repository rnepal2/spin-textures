"""Replay matched saved snapshots for the field step and ramp; no interpolation."""
import argparse
from pathlib import Path
import subprocess

import numpy as np
from PIL import Image, ImageColor, ImageDraw, ImageFont

from research_palette import palette
from src.atomistic import Material


def replay(paths, output, theme):
    records=[np.load(p) for p in paths]
    rows=[a["rows"] for a in records]
    spins=[a["s"] for a in records]
    t=rows[0][:,0]
    np.testing.assert_array_equal(t,rows[1][:,0])
    assert spins[0].shape==spins[1].shape and t[-1]==26.
    assert rows[0][0,2]<-.5 and rows[0][-1,2]>-.5 and rows[1][-1,2]<-.5
    n=spins[0].shape[1]
    c=palette(theme)
    W,H=2560,1440
    a=Image.new("RGB",(W,H),c["bg"])
    d=ImageDraw.Draw(a)
    def font(s,b=False):
        return ImageFont.truetype(f"/usr/share/fonts/truetype/dejavu/DejaVuSans{'-Bold' if b else ''}.ttf",s)
    f0,f1,f2,f3=font(68,True),font(30),font(39,True),font(26)
    def text(g,xy,s,f=f2,fill=None,anchor=None):
        g.text(xy,s,font=f,fill=c["ink"] if fill is None else fill,anchor=anchor)
    text(d,(87,63),"FIELD DRIVE  /  MATCHED ATOMISTIC REPLAYS",f1,c["muted"])
    text(d,(82,104),"Same peak field, different outcomes",f0)
    text(d,(90,205),f"{n} × {n} periodic triangular lattice  •  0 K  •  common relaxed start at 4 T",f1,c["muted"])
    panels=((86,336,1240,1150),(1320,336,2474,1150))
    for panel,label,color in zip(panels,("Abrupt 8 T step","8 ps linear rise to 8 T"),(c["collapse"],c["escape"])):
        d.rounded_rectangle(panel,radius=21,fill=c["panel"])
        text(d,(panel[0]+35,panel[1]+25),label,f2,color)
    d.line((105,1258,W-105,1258),fill=c["grid"],width=3)
    xa,xb=440,2220
    d.line((xa,1308,xb,1308),fill=c["axis"],width=3)
    for tt in (0.,4.,8.,12.,16.,20.,26.):
        x=xa+(xb-xa)*tt/26
        d.line((x,1294,x,1323),fill=c["axis"],width=3)
        text(d,(x,1333),f"{tt:g}",f3,c["muted"],"mt")
    text(d,(103,1295),"SIMULATED TIME (ps)",f3,c["muted"])
    text(d,(xa+(xb-xa)*16/26,1268),"Return to 4 T",f3,c["muted"],"mt")
    j,i=np.indices((n,n),dtype=float)
    j-=n/2+1/3; i-=n/2+1/3
    spacing=Material().spacing_nm
    x=spacing*(i+j/2); y=spacing*j*np.sqrt(3)/2
    mask=(abs(x)<3.55)&(abs(y)<1.9)
    mcolors=np.array([ImageColor.getrgb(c[k]) for k in ("spin_down","spin_zero","spin_up")],dtype=float)
    lut=np.concatenate([np.linspace(mcolors[0],mcolors[1],128,endpoint=False),
                        np.linspace(mcolors[1],mcolors[2],128)]).astype(int)
    bar_y=1208
    bar_x=1124
    for k,col in enumerate(lut.tolist()):
        d.line((bar_x+k,bar_y,bar_x+k,bar_y+13),fill=tuple(col),width=1)
    text(d,(bar_x-24,bar_y+6),"−1",f3,c["muted"],"rm")
    text(d,(bar_x+280,bar_y+6),"+1",f3,c["muted"],"lm")
    text(d,(bar_x+330,bar_y+6),"out-of-plane spin",f3,c["muted"],"lm")
    def render(k):
        current=a.copy(); g=ImageDraw.Draw(current)
        tt=t[k]
        text(g,(91,266),f"Elapsed simulation time  {tt:05.2f} ps",f2)
        for arr,sp,panel in zip(rows,spins,panels):
            B,q=arr[k,1:3]
            text(g,(panel[0]+35,panel[1]+95),f"Field {B:4.2f} T     Q = {'−1' if q<-.5 else '0'}",f2)
            cx=(panel[0]+panel[2])/2; cy=panel[1]+478; scale=145
            xy=np.column_stack([cx+x[mask]*scale,cy-y[mask]*scale])
            st=sp[k][mask]
            idx=np.rint((st[:,2]+1)*127.5).astype(int).clip(0,255)
            for (px,py),s,col in zip(xy,st,idx):
                g.ellipse((px-11,py-11,px+11,py+11),fill=tuple(lut[col]))
                if np.hypot(s[0],s[1])>.16:
                    pp=np.array([px,py]); delta=8*np.array([s[0],-s[1]])
                    v="white" if lut[col]@np.array([.2126,.7152,.0722])<88 else "#172332"
                    g.line([tuple(pp-delta),tuple(pp+delta)],fill=v,width=2)
            lx,ly=panel[0]+41,panel[3]-57
            g.line((lx,ly,lx+scale,ly),fill=c["ink"],width=4)
            text(g,(lx+scale/2,ly+9),"1 nm",f3,c["muted"],"mt")
        px=xa+(xb-xa)*tt/26
        g.ellipse((px-9,1299,px+9,1317),fill=c["accent"])
        return current
    # Repeat captured states around the charge event; elapsed time remains exact.
    watched=np.r_[np.linspace(0,1.45,26),np.linspace(1.45,1.95,44),
                  np.linspace(1.95,8,62),np.linspace(8,16,40),np.linspace(16,26,43)]
    idx=np.abs(t[:,None]-watched[None,:]).argmin(axis=0)
    ff=subprocess.Popen(["ffmpeg","-v","error","-y","-f","rawvideo","-pix_fmt","rgb24",
                         "-video_size",f"{W}x{H}","-framerate","24","-i","-",
                         "-an","-threads","2","-c:v","libx264","-preset","ultrafast","-crf","19",
                         "-pix_fmt","yuv420p","-movflags","+faststart",str(output)],stdin=subprocess.PIPE)
    try:
        for k in idx:
            ff.stdin.write(render(k).tobytes())
    finally:
        ff.stdin.close()
        if ff.wait()!=0:
            raise RuntimeError("Movie encoding failed")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("step",type=Path); p.add_argument("ramp",type=Path); p.add_argument("out",type=Path)
    p.add_argument("--theme",choices=("dark","light"),default="dark")
    a=p.parse_args(); replay((a.step,a.ramp),a.out,a.theme)
