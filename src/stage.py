"""Manim CE。把相同的文字轮廓缓存下来，供每帧的矢量图层重复使用。
画面坐标为 1920×1080，原点在左上角，任意 16:9 渲染尺寸均等比缩放。
"""
from __future__ import annotations
import math
from math import sin, cos, pi, sqrt, exp, atan2, hypot, log, tan
from functools import lru_cache
import numpy as np
import cairo
from manim import (Scene, Camera, ValueTracker, VMobject, MathTex, Text,
                   TexTemplate, linear, config)

TAU = 2*pi
D = pi/180
BG = '#08131F'
WHITE = '#F3F7FB'
SUB = '#B9CEDF'
MUTE = '#8CA8C1'
GRID = '#5B819F'
CYAN = '#51E2CC'
ICE = '#86CEFF'
GOLD = '#FFD276'
ORANGE = '#FF946D'
LILAC = '#BCA4FF'
DARK = '#06111E'
BLUE = '#497FB4'
# 三个坐标方向的色彩；流场另用青色（正）和珊瑚色（负）。
XYZ = (ICE, GOLD, LILAC)
FONT='Noto Sans SC'
LATIN='Bahnschrift'
tt=TexTemplate()
tt.add_to_preamble(r"\usepackage{xcolor}")
tt.add_to_preamble(r"""
\newcommand{\C}[1]{\textcolor[HTML]{51E2CC}{#1}}
\newcommand{\Y}[1]{\textcolor[HTML]{FFD276}{#1}}
\newcommand{\Oa}[1]{\textcolor[HTML]{FF946D}{#1}}
\newcommand{\I}[1]{\textcolor[HTML]{86CEFF}{#1}}
\newcommand{\V}[1]{\textcolor[HTML]{BCA4FF}{#1}}
\newcommand{\F}{\mathbf F}
\newcommand{\n}{\mathbf n}
\newcommand{\rr}{\mathbf r}
\newcommand{\e}{\varepsilon}
\newcommand{\dd}{\,\mathrm d}
\newcommand{\Div}{\operatorname{div}}
\newcommand{\Curl}{\operatorname{curl}}
""")

def clamp(x):
    return 0.0 if x<=0 else 1.0 if x>=1 else x

def smooth(t, a=0, b=1):
    x=clamp((t-a)/(b-a))
    return x*x*(3-2*x)

def span(t,a,b,d=.55):
    return smooth(t,a,a+d)*smooth(t,b,b-d)

def interp(t,*keys):
    for (a,x),(b,y) in zip(keys,keys[1:]):
        if t<=b: return x+(y-x)*smooth(t,a,b)
    return keys[-1][1]

def vec(angle):
    return np.array([cos(angle),-sin(angle)])

def xy(x,y):
    return np.array([float(x),float(y)])

@lru_cache(None)
def rgb(h):
    return tuple(int(h[i:i+2],16)/255. for i in (5,3,1))   # Cairo 的 ARGB32

def blend(h1,h2,v):
    a,b=rgb(h1),rgb(h2)
    v=clamp(v)
    return '#'+''.join(f'{round(255*(x+(y-x)*v)):02x}' for x,y in zip(a[::-1],b[::-1]))

class Outlines:
    """保存 Manim 字形的三次 Bézier 路径。多色公式保留 TeX 的颜色。"""
    def __init__(self,m):
        self.w,self.h=m.width,m.height
        self.layers=[]
        o=m.get_center()[:2]
        c=cairo.Context(cairo.RecordingSurface(cairo.CONTENT_COLOR_ALPHA,None))
        last=None
        for g in m.family_members_with_points():
            col=g.get_fill_color().to_hex()
            if last != col:
                if last: self.layers.append((last,c.copy_path()))
                c.new_path()
                last=col
            for poly in g.get_subpaths():
                p=(poly[:,:2]-o)*[1,-1]
                c.move_to(*p[0])
                for v in p.reshape(-1,4,2):
                    c.curve_to(*v[1:].reshape(-1))
                c.close_path()
        if last: self.layers.append((last,c.copy_path()))

@lru_cache(None)
def outlines(formula,s,font,bold):
    if formula: return Outlines(MathTex(s,tex_template=tt))
    return Outlines(Text(s,font=font,font_size=48,weight='BOLD' if bold else 'NORMAL',
                         disable_ligatures=True, warn_missing_font=False))

class Ink:
    def __init__(self,ctx,svg=False):
        self.convert=(lambda name: rgb(name)[::-1]) if svg else rgb
        self.c=ctx
        self.alpha=1
        ctx.set_line_cap(cairo.LINE_CAP_ROUND)
        ctx.set_line_join(cairo.LINE_JOIN_ROUND)

    def color(self,col,a=1):
        self.c.set_source_rgba(*self.convert(col),clamp(a*self.alpha))

    def path(self,ps):
        c=self.c
        if not isinstance(ps,(tuple,list,np.ndarray)): ps=list(ps)
        if len(ps)<2: return
        c.move_to(*ps[0])
        for p in ps[1:]: c.line_to(*p)

    def line(self,A,B,col=WHITE,w=3,a=1,dash=None):
        if a*self.alpha<.001: return
        c=self.c
        c.move_to(*A);c.line_to(*B)
        c.set_line_width(w)
        if dash: c.set_dash(dash)
        self.color(col,a); c.stroke()
        if dash:c.set_dash([])

    def stroke(self,ps,col=WHITE,w=2,a=1,dash=None):
        if a*self.alpha<.001: return
        self.path(ps); c=self.c
        c.set_line_width(w)
        if dash: c.set_dash(dash)
        self.color(col,a); c.stroke()
        if dash:c.set_dash([])

    def poly(self,ps,col,a=1):
        if a*self.alpha<.001: return
        self.path(ps)
        self.c.close_path()
        self.color(col,a);self.c.fill()

    def circ(self,O,r,col=WHITE,w=2,a=1,fill=False,dash=None):
        if a*self.alpha<.001 or r<=0: return
        c=self.c
        c.arc(*O,r,0,TAU)
        self.color(col,a)
        if fill: c.fill()
        else:
            if dash:c.set_dash(dash)
            c.set_line_width(w);c.stroke()
            if dash:c.set_dash([])

    def ell(self,O,rx,ry,col=WHITE,w=2,a=1,fill=False,angle=0,dash=None):
        if a*self.alpha<.001 or rx<=0 or ry<=0:return
        c=self.c;c.save()
        c.translate(*O);c.rotate(angle);c.scale(rx,ry);c.arc(0,0,1,0,TAU);c.restore()
        self.color(col,a)
        if fill: c.fill()
        else:
            if dash:c.set_dash(dash)
            c.set_line_width(w);c.stroke()
            if dash:c.set_dash([])

    def arc(self,O,r,phi,psi,col=WHITE,w=3,a=1,dash=None):
        if a*self.alpha<.001 or r<=0:return
        c=self.c
        (c.arc_negative if psi>phi else c.arc)(*O,r,-phi,-psi)
        self.color(col,a);c.set_line_width(w)
        if dash:c.set_dash(dash)
        c.stroke()
        if dash:c.set_dash([])

    def grad(self,O,r,stops,a=1,offset=(0,0)):
        x,y=O
        pat=cairo.RadialGradient(x+offset[0],y+offset[1],0,x,y,r)
        for p,col,v in stops:
            pat.add_color_stop_rgba(p,*self.convert(col),clamp(v*a*self.alpha))
        self.c.arc(x,y,r,0,TAU);self.c.set_source(pat);self.c.fill()

    def glow(self,O,r,col=GOLD,a=1):
        if a*self.alpha<.001: return
        self.grad(O,r,[(0,col,.65),(.4,col,.19),(1,col,0)],a)

    def dot(self,O,r=8,col=WHITE,a=1):
        if a*self.alpha<.001:return
        self.glow(O,4*r,col,.8*a);self.circ(O,r+3,DARK,1,a,True)
        self.circ(O,r,col,1,a,True)

    def head(self,B,d,col=WHITE,h=18,a=1):
        if a*self.alpha<.001:return
        u=np.asarray(d,dtype=float)
        u/=max(hypot(*u),1e-8)
        v=xy(-u[1],u[0])
        self.poly((B,B-h*u+.414*h*v,B-.79*h*u,B-h*u-.414*h*v),col,a)

    def arrow(self,A,B,col=WHITE,w=5,a=1,h=23,halo=False):
        if a*self.alpha<.001: return
        d=np.asarray(B)-A
        L=hypot(*d)
        if L<1: return
        h=min(.48*L,h)
        if halo:
            self.line(A,B-.76*h/L*d,DARK,w+6,a*.8)
            self.head(B+2/L*d,d.copy(),DARK,h+5,a*.8)
        self.line(A,B-.75*h/L*d,col,w,a)
        self.head(B,d.copy(),col,h,a)

    def glyph(self,formula,s,x,y,size,col=WHITE,a=1,anchor='c',maxw=1800,bold=False,
              halo=0,font=FONT):
        if a*self.alpha<.002:return 0
        g=outlines(formula,s,font,bold)
        scale=min((2.04 if formula else 1.5)*size,maxw/max(.0001,g.w))
        w=g.w*scale
        if anchor=='l':x+=w/2
        if anchor=='r':x-=w/2
        c=self.c;c.save();c.translate(x,y);c.scale(scale,scale)
        if halo:
            for key,path in g.layers:c.append_path(path)
            self.color(DARK,.94*a);c.set_line_width(halo*2/scale);c.stroke()
        for key,path in g.layers:
            c.append_path(path);self.color(col if key=='#FFFFFF' else key,a);c.fill()
        c.restore()
        return w

    def txt(self,s,x,y,size=36,col=WHITE,a=1,anchor='c',maxw=1800,bold=False,halo=0,font=FONT):
        return self.glyph(False,s,x,y,size,col,a,anchor,maxw,bold,halo,font)

    def math(self,s,x,y,size=52,col=WHITE,a=1,anchor='c',maxw=1800,halo=0):
        return self.glyph(True,s,x,y,size,col,a,anchor,maxw,False,halo)

    def number(self,s,x,y,size=48,col=WHITE,a=1):
        # 等宽排列的动态读数，字符宽度不影响位置
        w=size*.57
        off=[.53*w if c=='.' else w for c in s]
        x-=sum(off)/2
        for c,dx in zip(s,off):
            self.txt(c,x+dx*.5,y+(.27*size if c=='.' else 0),size,col,a,font=LATIN)
            x+=dx

    def title(self,idx,name,eng,q,accent):
        self.txt(f'0{idx}',86,86,42,accent,anchor='l',font=LATIN)
        self.line((160,60),(160,111),accent,4)
        self.txt(name,193,82,64,WHITE,anchor='l',bold=True)
        self.txt(eng,358,92,34,accent,anchor='l',font=LATIN)
        self.txt(q,1835,86,44,WHITE,anchor='r',bold=True)
        self.line((84,152),(1836,152),GRID,2,.40)

    def tag(self,s,x=1435,y=230,a=1,col=SUB,size=34):
        self.txt(s,x,y,size,col,a,bold=True,maxw=805)

    def eq(self,s,y=360,size=54,a=1,col=WHITE,x=1435,mw=830):
        self.math(s,x,y,size,col,a,maxw=mw)

    def cap(self,t,entries,end):
        self.line((112,921),(1808,921),GRID,2,.40)
        for i,(start,s) in enumerate(entries):
            stop=entries[i+1][0] if i+1<len(entries) else end+.4
            a=span(t,start-.21,stop+.01,.23) if start else smooth(t,stop+.01,stop-.22)
            self.txt(s,960,991+(1-a)*6,42,WHITE,a,maxw=1740)

class VectorFrame(VMobject):
    """一层可随 Manim 时间轴定位的参数化矢量图。"""
    def __init__(self,draw):
        super().__init__()
        self.draw_fn=draw
        self.seconds=0.
        self.set_points_as_corners([[-7,-4,0],[7,4,0]])

class VectorCamera(Camera):
    def display_vectorized(self,mob,ctx):
        if not isinstance(mob,VectorFrame):return super().display_vectorized(mob,ctx)
        ctx.save();ctx.identity_matrix()
        ctx.scale(self.pixel_width/1920,self.pixel_height/1080)
        mob.draw_fn(Ink(ctx),mob.seconds)
        ctx.restore()
        return self

class Lecture(Scene):
    """每一节可独立运行。连续的 ValueTracker 驱动图形和公式。"""
    length=0
    def __init__(self,**kwargs):
        kwargs['camera_class']=VectorCamera
        super().__init__(**kwargs)

    def construct(self):
        clock=ValueTracker(0)
        layer=VectorFrame(type(self).diagram)
        def update(m):
            m.seconds=clock.get_value()
        layer.add_updater(update)
        self.add(clock,layer)
        self.play(clock.animate.set_value(self.length),rate_func=linear,run_time=self.length)

def backdrop(g):
    # 底色由 Manim 相机给出
    g.grad((498,531),610,[(0,'#12365A',.49),(.61,'#0F2841',.27),(1,BG,0)])

def thin_grid(g,O,s=80,a=1):
    x,y=O
    for i in range(-6,7):
        for j in range(-4,5):
            p=x+i*s; q=y+j*s
            v=clamp(1.5-(i/5.9)**2-(j/4.7)**2)
            if v>0 and 183<q<881 and 40<p<976:
                g.line((p-4,q),(p+4,q),GRID,1.35,v*.55*a)
                g.line((p,q-4),(p,q+4),GRID,1.35,v*.55*a)

def readout(g,tvalue,lo,hi,x=1435,y=742,w=605,a=1,exact=None):
    """正负刻度，颜色与图中方向一致。"""
    r=clamp((tvalue-lo)/(hi-lo))
    col=CYAN if tvalue>.005 else ORANGE if tvalue<-.005 else WHITE
    g.line((x-w/2,y),(x+w/2,y),GRID,5,.69*a)
    for f in (-.5,-.25,0,.25,.5):
        h=12 if f in (-.5,0,.5) else 6
        g.line((x+w*f,y-h),(x+w*f,y+h),SUB,2.4,a*.87)
    q=x+w*(r-.5)
    g.line((x,y),(q,y),col,6,a)
    g.dot((q,y),9,col,a)
    if exact: g.math(exact,q,y-56,48,col,a)
    else:
        s=f'{tvalue:+.2f}' if abs(tvalue)>=.005 else '0'
        g.number(s,q,y-54,53,col,a)
    return col

def project(az,el):
    """三维正交投影。前两行分别为屏幕向右和向下，最后一行指向观众。"""
    return np.array([[cos(az),-sin(az),0],
                     [-sin(az)*sin(el),-cos(az)*sin(el),-cos(el)],
                     [-sin(az)*cos(el),-cos(az)*cos(el),sin(el)]])

def orient(g,A,B,col=GOLD,a=1):
    """在两端标出测量长度。"""
    v=np.array(B)-A
    n=xy(-v[1],v[0])/max(1,hypot(*v))
    g.line(A,B,col,2.6,a)
    for p in (A,B):g.line(p-9*n,p+9*n,col,2.6,a)
