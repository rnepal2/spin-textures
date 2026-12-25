from pathlib import Path
import subprocess
import numpy as np
from PIL import Image,ImageDraw,ImageFont
from current_render import triangle_stencil
P=Path(__file__).resolve().parents[1]/'data/movies'; M=Path(__import__('sys').argv[1]); M.mkdir(parents=True,exist_ok=True)
BG='#14171D';INK='#EEF3FA';COLOR=np.array([[240,138,132],[48,59,75],[128,197,245]])
runs=[np.load(P/f'torque-{b:g}.npz') for b in (3.5,4)]
np.testing.assert_allclose(runs[0]['time_ps'],runs[1]['time_ps'])
def font(n,b=False): return ImageFont.truetype('DejaVuSans-Bold.ttf' if b else 'DejaVuSans.ttf',n)
def mag(z,w,h):
 k,l,r,lo,u,v,top=triangle_stencil(*z.shape,True,w,h);a,b,c,d=z[l,k],z[l,r],z[lo,k],z[lo,r]
 val=np.clip(np.where(top,a*(1-u-v)+b*u+c*v,b*(1-v)+c*(1-u)+d*(u+v-1)),-1,1)
 return Image.fromarray(np.stack([np.interp(val,[-1,0,1],COLOR[:,i]) for i in range(3)],axis=-1).astype(np.uint8))
def draw(i):
 im=Image.new('RGB',(1920,1080),BG);d=ImageDraw.Draw(im);t=runs[0]['time_ps'][i]
 d.text((960,42),f't = {t:.1f} ps',anchor='mt',font=font(42),fill=INK)
 # Underline actual on/off interval with a concise field-equivalent pulse trace.
 d.line((791,106,1129,106),fill='#394657',width=3);d.line((791,106,791+338*4/20,106),fill='#FFB477',width=6)
 v=791+338*t/20;d.ellipse((v-5,101,v+5,111),fill=INK)
 for x,r,b in [(72,runs[0],3.5),(1000,runs[1],4)]:
  w=848;h=round(w*np.sqrt(3)/2);y=198
  d.text((x,135),f'{b:g} T-equivalent',font=font(39,True),fill=INK)
  q=r['q'][i];q=0 if abs(q)<.005 else q
  d.text((x+w,140),f'Q = {q:.0f}',anchor='ra',font=font(36),fill=INK)
  im.paste(mag(r['mz'][i],w,h),(x,y))
  # No artificial boundaries/edges in the film.
  sb=w/(64*.272);sy=y+h+42
  d.line((x+12,sy,x+12+sb,sy),fill=INK,width=4);d.text((x+12+sb/2,sy+10),'1 nm',anchor='mt',font=font(25),fill=INK)
 return im
with subprocess.Popen(['ffmpeg','-v','error','-y','-f','rawvideo','-pixel_format','rgb24','-video_size','1920x1080','-framerate','18','-i','-','-vf','tpad=stop_mode=clone:stop_duration=1.5','-c:v','libx264','-threads','2','-crf','20','-pix_fmt','yuv420p','-movflags','+faststart',str(M/'torque-collapse.mp4')],stdin=subprocess.PIPE) as enc:
 for i in range(41):
  buf=draw(i).tobytes()
  for _ in range(3):enc.stdin.write(buf)
 enc.stdin.close();assert enc.wait()==0
draw(18).save(M/'torque-collapse-poster.png')
