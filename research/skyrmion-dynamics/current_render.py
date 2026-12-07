"""Render timed current-pulse observations from two matched E4 run files."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from PIL import Image, ImageDraw, ImageFont

PAPER = "#f9f6ef"
INK = "#162e37"
MUTED = "#526971"
OPEN = "#1b776c"
PERIODIC = "#a25325"
GRID = "#d7dedb"
FONT = "DejaVuSans.ttf"
BOLD = "DejaVuSans-Bold.ttf"


def font(n, bold=False):
    return ImageFont.truetype(BOLD if bold else FONT, n)


def magnetization_image(z, py, nx_px=811, ny_px=677):
    ny,nx = z.shape
    j = np.linspace(ny if py else ny-1, 0, ny_px)[:, None]
    i = np.linspace(0, nx, nx_px, endpoint=False)[None, :]-j/2
    k = np.floor(i).astype(int)
    l = np.floor(j).astype(int)
    u,v = i-k,j-l
    right = (k+1) % nx
    lower = (l+1) % ny if py else np.minimum(l+1,ny-1)
    a,b,c,d = z[l%ny,k%nx],z[l%ny,right],z[lower,k%nx],z[lower,right]
    # Linear interpolation on precisely the triangles used for lattice Q.
    val = np.clip(np.where(u+v <= 1, a*(1-u-v)+b*u+c*v, b*(1-v)+c*(1-u)+d*(u+v-1)), -1, 1)
    knots = [-1.,-.35,.25,.75,1.]
    rgb = np.array([[47,23,92],[95,51,137],[163,145,193],[228,222,231],[250,246,228]])
    return Image.fromarray(np.stack([np.interp(val,knots,rgb[:,i]) for i in range(3)],axis=-1).astype(np.uint8))


def frame(meta, spins, i, target=(1920,1080)):
    assert target == (1920,1080), "Layout coordinates are defined for 1920×1080"
    im = Image.new("RGB",target,PAPER)
    d = ImageDraw.Draw(im)
    left,right,top = 70, 1040, 230
    w = 811
    chart_y = 993
    t = meta[0]["rows"][i]["time_ps"]
    pulse = meta[0]["pulse_ps"]
    d.text((70,41),"SPIN TEXTURES  /  DAMPING-LIKE TORQUE",font=font(22,True),fill=MUTED)
    d.text((70,83),"Same pulse. Different fate.",font=font(58,True),fill=INK)
    phase = "PULSE ON" if t < pulse else "RECOVERY"
    d.text((1837,88),f"t = {t:04.1f} ps    {phase}",anchor="ra",font=font(30,True),fill=INK)
    d.text((1837,131),f"{meta[0]['nx']} × {meta[0]['ny']} · 4 T bias · 1 T field-equivalent torque during pulse",
           anchor="ra",font=font(22),fill=MUTED)
    for k,(x,color,label) in enumerate([(left, OPEN, "Open across the strip"),(right, PERIODIC,"Periodic across the strip")]):
        py = bool(meta[k]["periodic"][1])
        h = round(w * (meta[k]["ny"] if py else meta[k]["ny"]-1) / meta[k]["nx"] * np.sqrt(3)/2)
        d.text((x,176),label,font=font(35,True),fill=INK)
        charge = meta[k]["rows"][i]["Q"]
        charge = 0.0 if abs(charge)<.0005 else charge
        d.text((x+w,184),f"Q = {charge:+.3f}".replace("+0.000","0.000"),anchor="ra",font=font(26,True),fill=color)
        im.paste(magnetization_image(spins[k][i,...,2],py,w,h),(x,top))
        d.rectangle((x,top,x+w,top+h),outline=MUTED,width=2)
        if not py:
            for y in [top,top+h]:
                d.line((x,y,x+w,y),fill=OPEN,width=4)
            d.text((x+w-16, top+16),"OPEN EDGE",anchor="ra",font=font(21,True),fill=INK)
        else:
            d.text((x+w-16, top+16),"PERIODIC SEAM",anchor="ra",font=font(21,True),fill=INK)
        sb = w / (meta[k]["nx"]*meta[k]["material"]["spacing_nm"])
        d.line((x+17,top+h-25,x+17+sb,top+h-25),fill=INK,width=3)
        d.text((x+17+sb/2,top+h-32),"1 nm",anchor="ms",font=font(21),fill=INK)
    x0,x1 = 100, 1825
    duration = meta[0]["rows"][-1]["time_ps"]
    def ck(t,q):
        return (x0+(x1-x0)*t/duration, chart_y-35*(q+1))
    for q in [-1,0]:
        _,y=ck(0,q)
        d.line((x0,y,x1,y),fill=GRID,width=2)
        d.text((x0-13,y),str(q).replace("-","−"),anchor="rm",font=font(20),fill=MUTED)
    d.text((57,chart_y-27),"Q",font=font(22,True),fill=INK)
    xp,_=ck(pulse,0)
    d.line((xp,chart_y-41,xp,chart_y+5),fill=GRID,width=2)
    for m,color in zip(meta,[OPEN,PERIODIC]):
        samples = [ck(b["time_ps"],b["Q"]) for b in m["rows"]]
        d.line(samples,fill=GRID,width=3)
        if i>0:
            d.line(samples[:i+1],fill=color,width=4)
        u,v=samples[i]; d.ellipse((u-5,v-5,u+5,v+5),fill=color)
    d.text((x0+28,chart_y+29),"PHYSICAL TIME",font=font(18,True),fill=MUTED)
    d.text((xp,chart_y+29),"PULSE OFF",anchor="ma",font=font(18,True),fill=MUTED)
    for x,text in [(x0,"0 ps"),(x1,f"{duration:g} ps")]:
        d.text((x,chart_y+29),text,anchor="ra",font=font(18),fill=MUTED)
    return im


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("open_run", type=Path, help="Run JSON; NPZ of same basename.")
    cli.add_argument("periodic_run", type=Path, help="Run JSON; NPZ of same basename.")
    cli.add_argument("output", type=Path)
    cli.add_argument("--still", type=float, help="Save nearest sampled time as PNG instead of MP4.")
    cli.add_argument("--fps", type=int, default=24)
    opts = cli.parse_args()
    paths = [opts.open_run,opts.periodic_run]
    meta = [json.loads(p.read_text()) for p in paths]
    spins = []
    time = [b["time_ps"] for b in meta[0]["rows"]]
    for p,m in zip(paths,meta):
        with np.load(p.with_suffix(".npz")) as a:
            np.testing.assert_allclose(a["time_ps"],time)
            np.testing.assert_allclose(a["time_ps"],[b["time_ps"] for b in m["rows"]])
            spins.append(a["spins"])
    if opts.still is not None:
        i = int(np.argmin(abs(np.array(time)-opts.still)))
        frame(meta,spins,i).save(opts.output)
        return
    cmd = ["ffmpeg","-v","error","-y","-f","rawvideo","-pixel_format","rgb24","-video_size","1920x1080",
           "-framerate",str(opts.fps),"-i","-","-vf","tpad=stop_mode=clone:stop_duration=2",
           "-c:v","libx264","-threads","2","-crf","20","-pix_fmt","yuv420p","-movflags","+faststart",str(opts.output)]
    with subprocess.Popen(cmd, stdin=subprocess.PIPE) as encoder:
        assert encoder.stdin is not None
        for i in range(len(time)):
            encoder.stdin.write(frame(meta,spins,i).tobytes())
        encoder.stdin.close()
        if encoder.wait() != 0:
            raise RuntimeError("ffmpeg encoding failed")


if __name__ == "__main__":
    main()
