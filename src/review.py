"""第四节  同时比较两个速度场，再把三个算子的坐标与几何定义排在一起。"""
from stage import *
from curl import rotor,swirl
from divergence import sphere,radial

RCAPS=[
(0,'左边的流体从球心向外散开，右边的流体绕轴旋转。哪只叶轮会转？'),
(5.6,'左边的速度场是函数 f 的梯度。它有正散度，中心的叶轮却不转。'),
(11.7,'右边的叶轮一直在转，但流体没有净流出。这里的散度为零。'),
(17.7,'梯度给出上升最快的方向，沿负梯度下降最快。散度看净外流，旋度看环量。'),
(25.0,'三个公式中的单位向量 n，依次是行进方向、球面外法向量和圆盘法向量。')]

def comparison(g,t,a=1):
    g.alpha=a
    g.title(4,'对照','COMPARISON','向外流，叶轮就一定会转吗？',GOLD)
    A=xy(494,454);B=xy(1426,454)
    for o in (A,B):
        g.grad(o,424,[(0,'#12365A',.54),(.73,'#0F2841',.23),(1,BG,0)])
    M=project(0,pi/2)
    g.c.save();g.c.translate(*A);g.c.scale(.694,.694)
    sphere(g,xy(0,0),231,-.55,.39,1,ICE,.62)
    radial(g,xy(0,0),231,t+80)
    g.c.restore()
    rotor(g,A,86,.47,M)
    swirl(g,B,228,t,M)
    rotor(g,B,86,t+.47,M)
    g.line((960,217),(960,863),GRID,2,.41)
    g.eq(r'\mathbf A=\nabla f=(x,y,z)',750,50,x=A[0])
    g.eq(r'\mathbf B=(-y,x,0)',750,50,x=B[0])
    g.eq(r'\nabla\cdot\mathbf A=\C{3},\qquad\nabla\times\mathbf A=\mathbf0',
         848,46,smooth(t,5.1,6.25),x=A[0])
    g.eq(r'\nabla\cdot\mathbf B=0,\qquad\nabla\times\mathbf B=\C{2\mathbf e_z}',
         848,46,smooth(t,10.85,12.15),x=B[0])
    g.eq(r'f=\tfrac12(x^2+y^2+z^2)',207,37,smooth(t,4.45,5.5),SUB,x=A[0])
    g.alpha=1

def mini_grad(g,o,t):
    for j in range(1,11):
        r=sqrt(j/10)*222
        g.ell(o,r,r/sqrt(3),ICE if j!=3 else GOLD,2.2 if j!=3 else 3,.53 if j!=3 else .92)
        g.ell(o,r,r/sqrt(3),ICE,1,.021,True)
    phi=.75+.35*sin(t*.63)
    R=222*sqrt(.3)
    p=o+xy(R*cos(phi),-R*sin(phi)/sqrt(3))
    u=xy(cos(phi),-sqrt(3)*sin(phi))
    u/=hypot(*u)
    v=xy(-u[1],u[0])
    g.line(p-100*v,p+100*v,WHITE,2,.83,[6,6])
    g.arrow(p,p+108*u,CYAN,6.5,1,24,True)
    g.arrow(p,p-108*u,ORANGE,6.5,1,24,True)
    g.dot(p,7)
    g.math(r'\nabla f',*(p+114*u+xy(41,3)),32,CYAN,halo=4)
    g.math(r'-\nabla f',*(p-117*u+xy(-66,0)),32,ORANGE,halo=4)

def summary(g,t,a=1):
    g.alpha=a
    g.txt('梯度、散度与旋度',83,81,58,WHITE,anchor='l',bold=True)
    g.math(r'\F=(P,Q,R),\quad\|\Y{\n}\|=1',1834,87,45,SUB,anchor='r')
    g.line((84,152),(1836,152),GRID,2,.42)
    for i,x in enumerate((353,960,1567)):
        y=411
        c=(CYAN,ICE,LILAC)[i]
        o=xy(x,y)
        g.grad(o,268,[(0,c,.085),(1,BG,0)])
        g.txt(('梯度','散度','旋度')[i],x,216,45,c,bold=True)
        g.txt(('沿单位方向的变化率','单位体积的净外通量','单位面积的有向环量')[i],
              x,610,33,SUB,bold=True)
    for x in (656.5,1263.5):g.line((x,200),(x,878),GRID,2,.39)
    mini_grad(g,xy(339,424),t)
    g.c.save();g.c.translate(960,411);g.c.scale(.43,.43)
    sphere(g,xy(0,0),233,-.45,.38)
    radial(g,xy(0,0),233,t+80)
    g.c.restore()
    u=vec(29*D)
    g.arrow(xy(960,411)+100*u,xy(960,411)+158*u,GOLD,4,1,19,True)
    g.math(r'\n',*(xy(960,411)+192*u),33,GOLD,halo=4)
    M=project(-.43,pi/2)
    swirl(g,xy(1567,411),143,t,M,.89,4)
    rotor(g,xy(1567,411),57,t,M)
    g.circ((1567,411),91,GOLD,2.5)
    g.head(xy(1567,411)+91*vec(.36),vec(.36+pi/2),GOLD,20)
    # 第一行是图中测到的量，第二行是通常的坐标公式。
    g.eq(r'\C{\nabla f(p)}\cdot\Y{\n}=\left.\frac{d}{dt}f(p+t\Y{\n})\right|_{t=0}',
         710,41,x=353,mw=549)
    g.eq(r'\I{\Div\F(p)}=\lim_{\e\to0}\frac{\iint_{\partial B_\e(p)}'
         r'\F\cdot\Y{\n}\dd S}{|B_\e(p)|}',710,40,x=960,mw=539)
    g.eq(r'\V{\Curl\F(p)}\cdot\Y{\n}=\lim_{\e\to0}\frac{'
         r'\oint_{\partial D_\e}\F\cdot \mathrm d\rr}{|D_\e|}',710,40,x=1567,mw=559)
    g.eq(r'\C{\nabla f}=(f_x,f_y,f_z)',847,43,x=353,mw=548)
    g.eq(r'\I{\nabla\cdot\F}=P_x+Q_y+R_z',847,41,x=960,mw=556)
    g.eq(r'\V{\nabla\times\F}=\left(\begin{smallmatrix}'
         r'R_y-Q_z\\ P_z-R_x\\ Q_x-P_y\end{smallmatrix}\right)',846,45,x=1567,mw=555)
    g.alpha=1

def review(g,t):
    if t<17.86:comparison(g,t,1-smooth(t,17.15,17.86))
    if t>17.5:summary(g,t,smooth(t,17.5,18.38))
    g.cap(t,RCAPS,33)
