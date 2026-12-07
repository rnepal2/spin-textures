"""Reproduce and render the zero-temperature field-step film from Spirit spin states."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from field_gate import MAT, REVISION, ROT, configure, seed
from src.atomistic import TriangularLattice


def triangle_geometry(a, indices):
    u, v, w = a.reshape(-1, 3)[indices].transpose(1, 0, 2)
    return np.einsum("ij,ij->i", u, np.cross(v, w)), 1 + np.sum(u*v + v*w + w*u, axis=1)


def capture(out, n=96, window_only=False):
    from spirit import hamiltonian, simulation, state, system, version
    from spirit.parameters import llg

    if version.revision != REVISION:
        raise ValueError(f"Expected Spirit {REVISION}; found {version.version_full}")
    lattice = TriangularLattice(n, n, True)
    triangles = lattice.triangles
    data = {}
    with state.State(quiet=True) as p:
        configure(p, n, n, True, MAT, 4)
        native = system.get_spin_directions(p)
        native[:] = seed(n, 1/3).reshape(-1, 3) @ ROT.T
        simulation.start(p, simulation.METHOD_LLG, simulation.SOLVER_LBFGS_OSO,
                         n_iterations=4000, n_iterations_log=4000)
        initial = native.copy()
        llg.set_direct_minimization(p, False)
        llg.set_damping(p, .1)
        llg.set_temperature(p, 0)
        llg.set_stt(p, False, 0, [0, 1, 0])
        llg.set_convergence(p, 0)
        for dt in (.001, .0005):
            native[:] = initial
            llg.set_timestep(p, dt)
            hamiltonian.set_field(p, 8., [0, 0, 1])
            dense_ps = np.arange(0, 2.2501, .005 if dt == .0005 else .01)
            times = dense_ps if window_only else np.r_[dense_ps, [3, 4, 6, 9, 12, 16, 18, 22, 26]]
            states, charge, max_angles, poles, steps = [], [], [], [], 0
            events, last = [], None
            max_r = 0.
            for t in times:
                target = round(t / dt)
                if t >= 16 and steps == round(16 / dt):
                    hamiltonian.set_field(p, 4., [0, 0, 1])
                count = target - steps
                if count:
                    run = simulation.start(p, simulation.METHOD_LLG, simulation.SOLVER_SIB,
                                           n_iterations=count, n_iterations_log=count)
                    assert run.total_iterations == count
                a = (native @ ROT).reshape(n,n,3)
                if dt == .0005:
                    states.append(a.astype(np.float32))
                max_r = max(max_r, float(np.max(abs(np.linalg.norm(a,axis=-1)-1))))
                u, v = terms = triangle_geometry(a, triangles)
                q = np.arctan2(u, v).sum() / (2*np.pi)
                charge.append(float(q))
                poles.append(float(a[...,2].min()))
                if last is not None and abs(charge[-2] - q) > .5:
                    t0, (u0,v0) = last
                    affected = np.flatnonzero((v0 < 0) & (v < 0) & (u0*u < 0))
                    if len(affected) != 1:
                        raise AssertionError((t0,t,affected,u.min(),v.min()))
                    idx = affected[0]
                    events.append(dict(sample_bracket_ps=[float(t0),float(t)],
                                       triangle_ji=(np.column_stack(np.divmod(triangles[idx], n))).tolist(),
                                       determinant_before_after=[float(u0[idx]),float(u[idx])],
                                       denominator_before_after=[float(v0[idx]),float(v[idx])]))
                last = (t, terms)
                steps = target
            if len(events) != 1 or max_r > 1e-8 or abs(charge[0]+1) > 1e-8 or abs(charge[-1]) > 1e-8 or (not window_only and poles[-1] < .99):
                raise AssertionError((dt,max_r,charge[0],charge[-1],poles[-1],events))
            data[str(dt)] = dict(events=events, final_q=charge[-1], final_min_mz=poles[-1], max_norm_error=max_r,
                                 dense_output_interval_ps=float(dense_ps[1]), dense_output_end_ps=2.25)
            if dt == .0005:
                np.savez_compressed(out/"field_film_states.npz", time_ps=times,
                                    state=np.asarray(states), Q=charge, min_mz=poles)
    b0, b1 = (data[d]["events"][0]["sample_bracket_ps"] for d in ("0.001", "0.0005"))
    if abs(np.mean(b0) - np.mean(b1)) > .015:
        raise AssertionError(f"Timestep checks disagree: {b0}, {b1}")
    report = dict(size=n, spirit_revision=REVISION, temperature_K=0, damping=.1, initial_field_T=4,
                  pulse_field_T=8, pulse_duration_ps=16, final_time_ps=2.25 if window_only else 26,
                  recovery_audited=not window_only, timestep_runs=data)
    (out/"field_film_diagnostics.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report, indent=2), flush=True)


def render(out, source=None, theme="dark"):
    from PIL import Image, ImageColor, ImageDraw, ImageFont
    from research_palette import palette

    source = out if source is None else source
    with np.load(source/"field_film_states.npz") as z:
        states, times, charge = (z[k] for k in ("state", "time_ps", "Q"))
    report = json.loads((source/"field_film_diagnostics.json").read_text())
    event, = report["timestep_runs"]["0.0005"]["events"]
    t_before,t_after = event["sample_bracket_ps"]
    tris = np.array(event["triangle_ji"])
    n = report["size"]
    W, H = 3840, 2160
    colors = palette(theme)
    paper, panel, ink, muted, accent = (colors[k] for k in ("bg", "panel", "ink", "muted", "collapse"))
    fonts = Path("/usr/share/fonts/truetype/dejavu")
    def font(size, bold=False):
        return ImageFont.truetype(str(fonts/("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf")), size)
    lead, summary, readout, label = font(114,True), font(45), font(74,True), font(46,True)
    medium, small, micro = font(40), font(34), font(30)
    b = Image.new("RGB",(W,H),paper)
    d = ImageDraw.Draw(b)
    def put(draw, xy, words, f=small, fill=ink, anchor=None):
        draw.text(xy,words,font=f,fill=fill,anchor=anchor)
    put(d,(158,90),"MAGNETIC FIELD  /  ATOMISTIC SIMULATION", label,muted)
    put(d,(150,151),"Field-driven collapse",lead)
    put(d,(160,318),f"{n} × {n} triangular lattice   •   periodic boundaries   •   0 K   •   Spirit atomistic simulation",summary,muted)
    for geometry, title in [((150,525,2330,1733),"Spin texture"),((2450,525,3690,1733),"Atomic-scale view")]:
        d.rounded_rectangle(geometry,radius=26,fill=panel)
        put(d,(geometry[0]+45,geometry[1]+38),title,label)
    d.line((160,1828,3685,1828),fill=colors["grid"],width=3)
    d.line((315,2013,3475,2013),fill=colors["axis"],width=5)
    for t in (0.,.5,1.,1.5,2.,2.25):
        pix = 315 + t/2.25*3160
        d.line((pix,1996,pix,2030),fill=muted,width=4)
        put(d,(pix,2040),f"{t:g}",micro,muted,"mt")
    ep=315+(t_before+t_after)/2/2.25*3160
    d.line((ep,1968,ep,2015),fill=accent,width=5)
    put(d,(ep+20,1962),"Q changes",small,accent,"lb")
    put(d,(290,1935),"SIMULATED TIME (ps)",small,muted)
    # Simulated sites plotted in real triangular-lattice coordinates.
    cy,cx=tris.mean(axis=0)
    j,i=np.indices((n,n),dtype=float)
    x=(i-cx+(j-cy)/2)*MAT.spacing_nm
    y=(j-cy)*MAT.spacing_nm*np.sqrt(3)/2
    rgb_mz=np.array([ImageColor.getrgb(colors[key]) for key in ("spin_down","spin_zero","spin_up")],dtype=float)
    lut=np.concatenate([np.linspace(rgb_mz[0],rgb_mz[1],128,endpoint=False),np.linspace(rgb_mz[1],rgb_mz[2],128)]).astype(int)
    srgb = lut/255
    linear = np.where(srgb <= .04045, srgb/12.92, ((srgb+.055)/1.055)**2.4)
    arrow_ink = np.where(linear @ [.2126,.7152,.0722] > .18, "#111820", "#FFFFFF")
    lut=[tuple(row) for row in lut]
    cams=[((1230,1160),195,(-5.0,5.0,-2.35,2.35),24),
          ((3070,1160),545,(-1.02,1.02,-.86,.86),45)]
    cam_data=[]
    for (sx,sy),scale,(xmin,xmax,ymin,ymax),r in cams:
        mask=(x>=xmin)&(x<=xmax)&(y>=ymin)&(y<=ymax)
        xy=np.column_stack([sx+x[mask]*scale,sy-y[mask]*scale])
        tx=np.column_stack([sx+x[tuple(tris.T)]*scale,sy-y[tuple(tris.T)]*scale])
        cam_data.append((mask,xy,tx,r,scale))
    def picture(k):
        t,a,q=times[k],states[k],charge[k]
        image=b.copy()
        c=ImageDraw.Draw(image)
        put(c,(160,441),f"t = {t:06.3f} ps",readout)
        put(c,(1040,441),f"Q = {'−1' if q<-.5 else '0'}",readout,accent if q>-.5 else ink)
        put(c,(1570,459),"4 T → 8 T at t = 0",medium,muted)
        for m,(mask,xy,tri,r,scale) in enumerate(cam_data):
            v=a[mask]
            values=np.clip(np.rint((v[:,2]+1)*127.5),0,255).astype(int)
            for (sx,sy),(mx,my,mz),entry in zip(xy,v,values):
                c.ellipse((sx-r,sy-r,sx+r,sy+r),fill=lut[entry])
                mag=np.hypot(mx,my)
                if mag>.04:
                    half=(r*.84)
                    ex,ey=sx+half*mx,sy-half*my
                    bx,by=sx-half*mx,sy+half*my
                    # Select a legible foreground across red, neutral and blue sites.
                    cl = arrow_ink[entry]
                    c.line((bx,by,ex,ey),fill=cl,width=3 if m==0 else 6)
                    vx,vy=mx/mag,-my/mag
                    le=(4 if m==0 else 8)
                    c.polygon([(ex+le*vx,ey+le*vy),(ex-le*vx-le*vy,ey-le*vy+le*vx),
                               (ex-le*vx+le*vy,ey-le*vy-le*vx)],fill=cl)
            if m==1 and t>=t_before-.12:
                c.line([tuple(point) for point in np.r_[tri,tri[:1]]],fill=accent,width=9,joint="curve")
            sx,sy=((245,1640),(2545,1640))[m]
            length=scale if m==0 else scale*.5
            c.line((sx,sy,sx+length,sy),fill=ink,width=8)
            put(c,(sx,sy+16),"1 nm" if m==0 else "0.5 nm",micro)
        if t >= t_before-.12:
            put(c,(3600,1650),"Charge-changing triangle",small,accent,"rs")
        for step in range(150):
            c.line((1350+step*5,1650,1350+step*5,1680),fill=lut[round(step/149*255)],width=5)
        put(c,(1305,1644),"−1",micro,ink,"rt")
        put(c,(1725,1692),"0",micro,ink,"mt")
        put(c,(2130,1644),"+1",micro,ink,"lt")
        put(c,(1325,1692),"Out-of-plane spin",micro,ink,"rt")
        pix=315+t/2.25*3160
        c.ellipse((pix-15,1998,pix+15,2028),fill=accent if q>-.5 else ink)
        return image

    # Playback emphasizes the abrupt event; labels remain physical times from stored states.
    seconds = np.interp(np.arange(0,288)/24,[0,.5,3.7,8.6,10.9,12.],
                        [0,0,max(.1,t_before-.18),min(2.25,t_after+.18),2.25,2.25])
    frames=np.searchsorted(times,seconds,side="right")-1
    movie=out/"Spin-Textures-8T-field-pulse-4K.mp4"
    cmd=["ffmpeg","-y","-loglevel","error","-f","rawvideo","-pix_fmt","rgb24","-s",f"{W}x{H}",
         "-r","24","-i","-","-c:v","libx264","-preset","ultrafast","-threads","4",
         "-crf","18","-pix_fmt","yuv420p","-movflags","+faststart",str(movie)]
    with subprocess.Popen(cmd,stdin=subprocess.PIPE) as p:
        old=-1
        for k in frames:
            if k!=old:
                frame=picture(k).tobytes()
                old=k
            p.stdin.write(frame)
        p.stdin.close()
        if p.wait():
            raise RuntimeError("ffmpeg failed")
    picture(int(np.argmin(abs(times-t_before)))).save(out/"Spin-Textures-field-pulse-before.png")
    picture(int(np.argmin(abs(times-t_after)))).save(out/"Spin-Textures-field-pulse-after.png")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--size",type=int,default=96)
    cli.add_argument("--theme",choices=("dark","light"),default="dark")
    cli.add_argument("--source",type=Path,help="Read saved states from this folder in --render-only mode.")
    cli.add_argument("--no-render",action="store_true")
    cli.add_argument("--render-only",action="store_true")
    cli.add_argument("--window-only",action="store_true",help="Only integrate the rendered interval; do not audit recovery.")
    flags = cli.parse_args()
    if flags.source is not None and not flags.render_only:
        cli.error("--source requires --render-only to preserve recorded data")
    flags.out.mkdir(exist_ok=True, parents=True)
    if not flags.render_only:
        capture(flags.out, flags.size, flags.window_only)
    if not flags.no_render:
        render(flags.out, flags.source, flags.theme)
