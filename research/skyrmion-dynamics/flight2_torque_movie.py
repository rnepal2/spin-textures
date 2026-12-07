"""Replay actual matched 36 ps trajectories. No interpolated time frames."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from current_render import frame


def render(open_path, periodic_path, out, theme, still=None):
    paths=[open_path,periodic_path]
    runs=[json.loads(p.read_text()) for p in paths]
    for key in ('nx','ny','B_DL_T','field_T','pulse_ps','recovery_ps'):
        if runs[0][key]!=runs[1][key]:
            raise ValueError(f'Comparison not matched on {key}')
    if runs[0]['periodic'][1] or not runs[1]['periodic'][1]:
        raise ValueError('Pass open then periodic run')
    times=np.array([r[0] for r in runs[0]['trace']])
    spins=[]
    for path,run in zip(paths,runs):
        run['rows']=[{'time_ps':r[0],'Q':r[1]} for r in run['trace']]
        with np.load(path.with_suffix('.npz')) as f:
            np.testing.assert_allclose(times,f['time_ps'],atol=1e-9)
            np.testing.assert_allclose(times,[r[0] for r in run['trace']],atol=1e-9)
            spins.append(f['spins'].astype(np.float32))
    if still is not None:
        index=int(np.argmin(abs(times-still)))
        frame(runs,spins,index,theme=theme).save(out)
        return
    cmd=['ffmpeg','-v','error','-y','-f','rawvideo','-pixel_format','rgb24','-video_size','1920x1080',
         '-framerate','18','-i','-','-vf','tpad=stop_mode=clone:stop_duration=2',
         '-c:v','libx264','-threads','2','-crf','18','-pix_fmt','yuv420p','-movflags','+faststart',str(out)]
    with subprocess.Popen(cmd,stdin=subprocess.PIPE) as encoder:
        for i in range(len(times)):
            encoder.stdin.write(frame(runs,spins,i,theme=theme).tobytes())
        encoder.stdin.close()
        if encoder.wait():
            raise RuntimeError('ffmpeg failed')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('open_run',type=Path)
    p.add_argument('periodic_run',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--theme',choices=['light','dark'],default='dark')
    p.add_argument('--still',type=float)
    a=p.parse_args()
    render(a.open_run,a.periodic_run,a.output,a.theme,a.still)
