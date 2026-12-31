"""用与成片相同的 Manim 相机渲染指定秒数。例：python preview.py g 5 15 30"""
from pathlib import Path
import sys
from PIL import Image
from stage import VectorCamera,VectorFrame,config

def get_diagram(k):
    if k=='g':from gradient import gradient as fn
    elif k=='d':from divergence import divergence as fn
    elif k=='c':from curl import curl as fn
    elif k=='r':from review import review as fn
    else: raise ValueError(k)
    return fn

def render(k,ts,width=960,out='_check'):
    Path(out).mkdir(exist_ok=True)
    Path('media/Tex').mkdir(parents=True,exist_ok=True)
    cam=VectorCamera(pixel_width=width,pixel_height=width*9//16,background_color='#08131F')
    m=VectorFrame(get_diagram(k))
    for t in ts:
        cam.reset()
        m.seconds=t
        cam.capture_mobjects([m])
        Image.fromarray(cam.pixel_array).convert('RGB').save(Path(out)/f'{k}{t:04.1f}.png')
        print(k,t,flush=True)

if __name__=='__main__':
    render(sys.argv[1],[float(i) for i in sys.argv[2:]])
