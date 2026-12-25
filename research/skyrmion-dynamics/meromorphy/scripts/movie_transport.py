from pathlib import Path
import json, subprocess
import numpy as np
from PIL import Image,ImageDraw,ImageFont
from current_render import triangle_stencil
P=Path(__file__).resolve().parents[1]/'data/movies'
M=Path(__import__('sys').argv[1]); M.mkdir(parents=True,exist_ok=True)
BG='#14171D'; INK='#EEF3FA'; MUTED='#B4C0D0'; COLOR=np.array([[240,138,132],[48,59,75],[128,197,245]])
runs=[];spins=[]
for label in ('open','periodic'):
 p=P/f'transport-{label}'
 r=json.loads(p.with_suffix('.json').read_text()); d=np.load(p.with_suffix('.npz'))
 np.testing.assert_allclose(d['time_ps'],[row[0] for row in r['trace']])
 runs.append(r); spins.append(d['mz'])
def font(n,bold=False):return ImageFont.truetype('DejaVuSans-Bold.ttf' if bold else 'DejaVuSans.ttf',n)
def mag(z,py,w,h):
 k,l,right,lower,u,v,upper=triangle_stencil(*z.shape,py,w,h)
 a,b,c,d=z[l,k],z[l,right],z[lower,k],z[lower,right]
 val=np.clip(np.where(upper,a*(1-u-v)+b*u+c*v,b*(1-v)+c*(1-u)+d*(u+v-1)),-1,1)
 return Image.fromarray(np.stack([np.interp(val,[-1,0,1],COLOR[:,i]) for i in range(3)],axis=-1).astype(np.uint8))
def frame(i):
 im=Image.new('RGB',(1920,1080),BG);d=ImageDraw.Draw(im)
 t=runs[0]['trace'][i][0];d.text((960,46),f't = {t:.0f} ps',anchor='mt',font=font(42),fill=INK)
 for k,(x,label) in enumerate([(72,'Open strip'),(1000,'Periodic film')]):
  r=runs[k];py=r['periodic'][1];w=848;h=round(w*(48 if py else 47)/48*np.sqrt(3)/2)
  q=r['trace'][i][1];q=0 if abs(q)<.005 else q
  d.text((x,135),label,font=font(39,True),fill=INK)
  d.text((x+w,140),f'Q = {q:.2f}',anchor='ra',font=font(36),fill=INK)
  y=198;im.paste(mag(spins[k][i],py,w,h),(x,y))
  if not py:
   for yy in (y,y+h):d.line((x,yy,x+w,yy),fill='#FFB477',width=4)
  sb=w/(48*r['material']['spacing_nm']); sy=y+h+42
  d.line((x+12,sy,x+12+sb,sy),fill=INK,width=4)
  d.text((x+12+sb/2,sy+10),'1 nm',anchor='mt',font=font(25),fill=INK)
 return im
with subprocess.Popen(['ffmpeg','-v','error','-y','-f','rawvideo','-pixel_format','rgb24','-video_size','1920x1080','-framerate','18','-i','-','-vf','tpad=stop_mode=clone:stop_duration=2','-c:v','libx264','-threads','2','-crf','18','-pix_fmt','yuv420p','-movflags','+faststart',str(M/'transport-and-escape.mp4')],stdin=subprocess.PIPE) as enc:
 for i in range(len(spins[0])):enc.stdin.write(frame(i).tobytes())
 enc.stdin.close();assert enc.wait()==0
frame(28).save(M/'transport-poster.png')
