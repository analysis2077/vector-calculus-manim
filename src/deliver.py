"""在本文件所在目录运行 python deliver.py --render 可重新制作全套素材。"""
from pathlib import Path
from fractions import Fraction
import os
import argparse
import shutil
import sys
import subprocess
import av

SRC=Path(__file__).resolve().parent
DEST=SRC.parent
MOVIES=SRC/'media/videos/vector_calculus/1080p30'
PARTS=[
    ('GradientLesson','01-梯度与最速下降',72),
    ('DivergenceLesson','02-散度与源汇',81),
    ('CurlLesson','03-旋度与环量',93),
    ('ComparisonLesson','04-对照与小结',33)]
WHOLE=DEST/'梯度、散度与旋度-从几何到公式.mp4'
STILLS=[
    ('r',27.7,'三种算子的几何与坐标定义'),
    ('g',5.6,'曲面和等高线'),
    ('g',17,'从割线到切线'),
    ('g',32.5,'方向导数和链式法则'),
    ('g',40,'梯度方向上升最快'),
    ('g',46,'等高线的切向'),
    ('g',52,'负梯度方向下降最快'),
    ('g',58.3,'最陡下坡的单位方向'),
    ('d',12,'源'),
    ('d',18.7,'汇'),
    ('d',24.1,'匀速流的散度为零'),
    ('d',39.5,'通量与体积的比值'),
    ('d',66.5,'细柱两端的差商'),
    ('d',78,'从通量到散度'),
    ('c',6.7,'刚体旋转的速度场'),
    ('c',20.9,'环量与圆盘面积'),
    ('c',34.4,'法线与旋度同向'),
    ('c',42,'法线与旋度垂直'),
    ('c',48.7,'法线与旋度反向'),
    ('c',63,'水平细条的贡献'),
    ('c',76.9,'竖直细条与负号'),
    ('c',89.6,'旋度的三个分量'),
    ('r',14.4,'径向流与旋转流的对照')]

def merge():
    outdir=DEST/'分段'
    outdir.mkdir(exist_ok=True)
    temp=SRC/'media'/'all-parts.mp4'
    chapters=[]
    total=0
    for i,(name,label,dur) in enumerate(PARTS):
        target=outdir/(label+'.mp4')
        shutil.copyfile(MOVIES/(name+'.mp4'),target)
        chapters.append(dict(id=1+i,start=total*1000,end=(total+dur)*1000,
                             time_base=Fraction(1,1000),metadata={'title':label}))
        total+=dur
    # 四节使用同一套 H.264 参数，直接拷贝压缩帧，保留原始画质和逐帧时间。
    with av.open(str(temp),'w',options={'movflags':'+faststart'}) as dst:
        dst.metadata['title']='梯度、散度与旋度 · 从几何到公式'
        dst.set_chapters(chapters)
        offset=0
        for i,(name,label,dur) in enumerate(PARTS):
            with av.open(str(MOVIES/(name+'.mp4'))) as src:
                v=src.streams.video[0]
                assert (v.width,v.height,v.average_rate,v.frames)==(1920,1080,30,dur*30)
                if i==0:
                    stream=dst.add_stream_from_template(v)
                    extra=v.codec_context.extradata
                assert v.codec_context.extradata==extra
                for packet in src.demux(v):
                    if packet.dts is None: continue
                    dt=int(Fraction(offset)/packet.time_base)
                    packet.pts+=dt
                    packet.dts+=dt
                    packet.stream=stream
                    dst.mux(packet)
            offset+=dur
    with av.open(str(temp)) as player:
        stream=player.streams.video[0]
        assert stream.frames==total*30 and player.duration==total*av.time_base
        assert len(player.chapters())==4
        print('合辑',stream.frames,'frames',total,'s',player.chapters(),flush=True)
    temp.replace(WHOLE)

def export_stills():
    import cairo
    from stage import VectorCamera, VectorFrame, Ink, BG
    from preview import get_diagram
    from PIL import Image
    (SRC/'media/Tex').mkdir(parents=True,exist_ok=True)
    illustrations=DEST/'图示'
    paths=illustrations/'矢量图-SVG'
    paths.mkdir(parents=True,exist_ok=True)
    cam=VectorCamera(pixel_width=3840,pixel_height=2160,background_color=BG)
    for i,(k,t,title) in enumerate(STILLS):
        fn=get_diagram(k)
        base=f'{i:02d}-{title}'
        m=VectorFrame(fn)
        m.seconds=t
        cam.reset()
        cam.capture_mobjects([m])
        Image.fromarray(cam.pixel_array).convert('RGB').save(illustrations/(base+'.png'),compress_level=5)
        # 文本与公式都写入轮廓，不需要在播放电脑上安装字体。
        with (paths/(base+'.svg')).open('wb') as stream:
            surface=cairo.SVGSurface(stream,1920,1080)
            surface.set_document_unit(cairo.SVG_UNIT_PX)
            ctx=cairo.Context(surface)
            ink=Ink(ctx,svg=True)
            ink.color(BG);ctx.paint()
            fn(ink,t)
            surface.finish()
        print(base,flush=True)

if __name__=='__main__':
    os.chdir(SRC)
    parser=argparse.ArgumentParser()
    parser.add_argument('--render',action='store_true',help='先调用 Manim 渲染四节视频')
    parser.add_argument('--stills-only',action='store_true',help='仅导出静态图')
    parser.add_argument('--video-only',action='store_true',help='仅生成视频和章节')
    args=parser.parse_args()
    if args.render:
        subprocess.run([sys.executable,'-m','manim','vector_calculus.py',*[p[0] for p in PARTS]],check=True)
    if not args.stills_only:merge()
    if not args.video_only:export_stills()
