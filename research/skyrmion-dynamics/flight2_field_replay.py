"""4K elapsed-time replay with the actual pulse and full-field and core lattice views."""
import argparse
from pathlib import Path
import subprocess

import numpy as np
from PIL import Image, ImageColor, ImageDraw, ImageFont

from research_palette import palette
from src.atomistic import Material


def movie(left,right,output,theme):
    paths=(left,right)
    cases=[]
    for k,p in enumerate(paths):
        with np.load(p) as f:
            rows,s,b,w=(f[i] for i in ("rows","s","peak","width"))
        assert rows.shape[0]==s.shape[0]
        cases.append((rows,s,float(b),float(w)))
    tmax=min(r[0][-1,0] for r in cases)
    n=cases[0][1].shape[1]
    assert all(c[1].shape[1:3]==(n,n) for c in cases)
    c=palette(theme)
    W,H=3840,2160
    base=Image.new("RGB",(W,H),c["bg"])
    d=ImageDraw.Draw(base)
    def font(n,b=False):
        return ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans"+("-Bold" if b else "")+".ttf",n)
    sans=(font(110,True),font(55,True),font(40),font(32),font(36,True))
    def txt(g,xy,s,i=2,color=None,anchor=None):
        g.text(xy,s,font=sans[i],fill=c["ink"] if color is None else color,anchor=anchor)
    txt(d,(134,84),"FIELD DRIVE  /  SIMULATED LATTICE",2,c["muted"])
    same_peak=cases[0][2]==cases[1][2]
    same_width=cases[0][3]==cases[1][3]
    title="Same field, different pulse lengths" if same_peak else "Same duration, different peak fields" if same_width else "Two field pulses, two outcomes"
    txt(d,(125,145),title,0)
    txt(d,(136,295),f"{n} × {n} periodic triangular lattice  •  0 K  •  relaxed at 4 T",2,c["muted"])
    panels=((124,475,1880,1800),(1960,475,3716,1800))
    j,i=np.indices((n,n),dtype=float)
    j-=n/2+1/3; i-=n/2+1/3
    spacing=Material().spacing_nm
    x=spacing*(i+j/2); y=spacing*j*np.sqrt(3)/2
    crop=(abs(x)<3.35)&(abs(y)<1.78)
    lutcols=np.array([ImageColor.getrgb(c[k]) for k in ("spin_down","spin_zero","spin_up")],dtype=float)
    lut=np.concatenate([np.linspace(lutcols[0],lutcols[1],128,endpoint=False),np.linspace(lutcols[1],lutcols[2],128)]).astype(np.uint8)
    spark=[]; full=[]; close=[]
    for panel, (_,_,peak,width) in zip(panels,cases):
        x0,y0,x1,y1=panel
        d.rounded_rectangle(panel,radius=24,fill=c["panel"])
        txt(d,(x0+50,y0+40),f"{peak:g} T peak  /  {width:g} ps pulse",1)
        plot=(x0+60,y0+202,x1-64,y0+416)
        xA,yA,xB,yB=plot
        v=lambda b:yB-(b-4)/(max(9.,max(q[2] for q in cases)+.7)-4)*(yB-yA)
        d.line((xA,yB,xB,yB),fill=c["axis"],width=2)
        d.line(((xA,v(peak)),(xA+(xB-xA)*width/tmax,v(peak)),(xA+(xB-xA)*width/tmax,v(4)),(xB,v(4))),fill=c["accent"],width=6)
        for t in (0,2,4,6,8,10,12):
            if t<=tmax:
                xval=xA+(xB-xA)*t/tmax
                d.line((xval,yB,xval,yB+13),fill=c["axis"],width=2)
                txt(d,(xval,yB+20),f"{t:g}",3,c["muted"],"mt")
        txt(d,(xB,yB+20),"ps",3,c["muted"],"mt")
        spark.append((xA,xB,yA,yB))
        # The inset is a primitive-coordinate view (not a spatial aspect ratio proxy).
        full.append((x0+110,y0+661,x0+523,y0+1074))
        txt(d,(x0+317,y0+619),f"Full {n} × {n} lattice",3,c["muted"],"mm")
        txt(d,(x0+1143,y0+619),"Core, real-space view",3,c["muted"],"mm")
        scale=161
        close.append((x0+1143+x[crop]*scale,y0+962-y[crop]*scale,scale))
        bar_x=x0+1076
        d.line((bar_x,y1-42,bar_x+scale,y1-42),fill=c["ink"],width=4)
        txt(d,(bar_x+scale/2,y1-33),"1 nm",3,c["muted"],"mt")
    for a,col in enumerate(lut):
        d.line((1575+a*2,1915,1575+a*2,1950),fill=tuple(col),width=2)
    txt(d,(1535,1932),"−1",3,c["muted"],"rm")
    txt(d,(2110,1932),"+1",3,c["muted"],"lm")
    txt(d,(1920,2005),"Out-of-plane spin  mᶻ",2,c["muted"],"mm")
    txt(d,(1920,2090),"One captured spin state per frame  •  Variable playback speed",3,c["muted"],"mm")
    elapsed=np.r_[np.linspace(0,.6,31),np.linspace(.6,2.7,105),np.linspace(2.7,5,35),np.linspace(5,tmax,48)]
    def image(t):
        im=base.copy()
        g=ImageDraw.Draw(im)
        txt(g,(132,390),f"Elapsed simulation time  {t:05.2f} ps",1)
        for (r,s,_,_),p,(xa,xb,ya,yb),fy,(xx,yy,scl) in zip(cases,panels,spark,full,close):
            ind=np.argmin(abs(r[:,0]-t))
            at,b,q=r[ind,:3]
            assert abs(at-t)<.014
            txt(g,(p[0]+54,p[1]+125),f"B = {b:.2f} T     Q = {int(round(q)):d}".replace("-","−"),4)
            ux=xa+(xb-xa)*at/tmax
            g.line((ux,ya-13,ux,yb),fill=c["ink"],width=3)
            si=s[ind]
            ci=np.rint((si[...,2]+1)*127.5).astype(int).clip(0,255)
            im.paste(Image.fromarray(lut[ci]).resize((fy[2]-fy[0],fy[3]-fy[1]),resample=Image.Resampling.NEAREST),(fy[0],fy[1]))
            st=si[crop]
            for px,py,v,col in zip(xx,yy,st,lut[ci[crop]]):
                g.ellipse((px-14,py-14,px+14,py+14),fill=tuple(col))
                if np.hypot(v[0],v[1])>.14:
                    vx,vy=12*v[0],-12*v[1]
                    color="#fbffff" if col@np.array([.2126,.7152,.0722])<100 else "#172332"
                    g.line((px-vx,py-vy,px+vx,py+vy),fill=color,width=3)
        return im
    common=cases[0][0][:,0]
    shared=np.array(sorted(set(common)&set(cases[1][0][:,0])))
    seq=shared[np.argmin(abs(elapsed[:,None]-shared),axis=1)]
    cmd=["ffmpeg","-v","error","-y","-f","rawvideo","-pix_fmt","rgb24","-video_size",f"{W}x{H}","-framerate","24","-i","-","-an","-threads","1","-c:v","libx264","-preset","ultrafast","-crf","18","-pix_fmt","yuv420p","-movflags","+faststart",str(output)]
    ff=subprocess.Popen(cmd,stdin=subprocess.PIPE)
    try:
        for t in seq: ff.stdin.write(image(t).tobytes())
    finally:
        ff.stdin.close()
        if ff.wait()!=0: raise RuntimeError("FFmpeg encoding failed")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("left",type=Path); p.add_argument("right",type=Path); p.add_argument("output",type=Path)
    p.add_argument("--theme",choices=("dark","light"),default="dark")
    a=p.parse_args()
    movie(a.left,a.right,a.output,a.theme)
