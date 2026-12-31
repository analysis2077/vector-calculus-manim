"""第一节  方向导数、梯度和最速下降。"""
from stage import *

GCAPS=[
(0,'把函数值看作高度。沿着发光的曲线走，高度保持不变。'),
(5.9,'从正上方看，每条椭圆都连着一组高度相同的点。'),
(10,'从 p 出发，沿单位向量 n 走。用 t 表示沿这个方向的有向距离。'),
(15.4,'把第二个点移回 p，右图的割线就趋近于切线。'),
(20.4,'这条切线的斜率，就是函数沿 n 的方向导数。'),
(25.1,'用链式法则，把沿途的变化拆成 x 和 y 两个方向的贡献。'),
(30,'两个偏导数组成梯度。它和单位方向的点积，就是刚才的斜率。'),
(35,'转动黄色的单位向量，只改变方向，比较同一点的斜率。'),
(39.2,'与梯度同向时，夹角为零，方向导数最大。'),
(44.3,'沿等高线的切线出发，斜率为零。再往前走，高度仍可能改变。'),
(50.0,'与梯度反向时，方向导数最小，所以沿负梯度下降最快。'),
(56.2,'只要梯度非零，就把负梯度除以它的长度，得到最陡的下坡方向。'),
(62.3,'每到一个新位置，都重新计算负梯度。下坡路线随地形弯曲。'),
(67.5,'在谷底，梯度为零，各个方向的一阶变化率也都为零。')]

def landscape(g,t):
    # f = x² + 3y²。以等高椭圆族和连接它们的曲线画透明抛物面。
    top=smooth(t,4.6,9.0)-.86*smooth(t,60.6,64)
    origin=xy(489+5*top,714-167*top)
    S=174+3*top
    el=(43+47*top)*D
    az=(1-top)*(-22+min(t,9)*2.2)*D
    if t>57: az=-14*D*(1-top)
    M=project(az,el)[:2]
    A=M[:,:2]*S
    fmax=20/3
    def pt(x,y,z=None):
        if z is None:z=x*x+3*y*y
        return origin+A@xy(x,y)+M[:,2]*68*z
    def ring(c,u):
        return pt(sqrt(c)*cos(u),sqrt(c/3)*sin(u),c)
    U=np.arange(0,TAU+.01,TAU/144)
    unit=np.array([np.cos(U),np.sin(U)/sqrt(3)]).T@A.T
    def loop(c,flat=False):
        return origin+sqrt(c)*unit+(0 if flat else M[:,2]*(68*c))
    # x,y 轴和投影；俯视时保持严格的等比例。
    thin_grid(g,(494,547),S/2,.84*top)
    g.stroke(loop(5.8,True),GRID,1.7,.33*(1-top),[6,9])
    g.stroke(loop(4/3,True),GOLD,1.8,.45*(1-top),[6,8])
    for direction,label,disp in [((2.58,0),'x',(8,29)),((0,1.92),'y',(-23,4))]:
        d=A@direction
        g.arrow(origin-d*min(1,(875-origin[1])/max(1,-d[1])),origin+d,SUB,2,.65,15)
        g.math(label,*(origin+d+disp),36,SUB,.95,halo=3)
    # 用三维网格近似曲面，薄层透明，谷底和背面仍可见。
    for j in range(20,0,-1):
        c=j/3
        col=blend('#205990','#35C0BE',j/20)
        g.poly(loop(c),col,.027+.018*(1-top))
    us=np.linspace(0,1,42)
    for i in range(32):
        ang=i*TAU/32
        h=A@xy(cos(ang),sin(ang)/sqrt(3))*sqrt(fmax)
        ps=origin+us[:,None]*h+(us**2)[:,None]*(M[:,2]*68*fmax)
        g.stroke(ps,ICE,1.8,.28*(1-top))
    for j in range(1,21):
        c=j/3
        col=blend('#6A9EDC','#5EECDC',j/20)
        g.stroke(loop(c),col,(2.7 if j%4==0 else 1.65),(.80 if j%4==0 else .5))
    # p 所在的等高线
    g.stroke(loop(4/3),GOLD,3,.9*(1-.64*smooth(t,10,12)))
    theta0=pi/6
    u0=theta0-2.6*(1-smooth(t,.1,5.3))
    if t<8:
        g.stroke([ring(4/3,u) for u in np.linspace(theta0-2.6,u0,80)],GOLD,5,
                 1-smooth(t,5.3,8))
    p=ring(4/3,u0)
    g.line(p,pt(sqrt(4/3)*cos(u0),2/3*sin(u0),0),GOLD,2,(1-top)*.6,[7,6])
    if t<=10:
        g.dot(p,10,GOLD)
        g.math('p',*(p+xy(17,31)),43,WHITE,smooth(t,4.2,5.4),halo=4)
        v=ring(4/3,2.3)
        g.line(v,v+xy(-44,-90),GOLD,2,.87*top**1.75)
        g.math(r'f=\tfrac43',*(v+xy(-48,-123)),41,GOLD,top**1.75,halo=5)
    return origin,p,pt,A,top

def angle(t):
    return D*interp(t,(0,10),(35.6,10),(39,45),(41.3,45),
                    (44.4,135),(46.8,135),(50.15,225))

def chart(g,t,x,y,w,h,a=1):
    # 真实的截线 f(p+t n)−f(p)=bt+ct²，不用预制图像插值
    phi=angle(t)
    b=2*(cos(phi)+sin(phi)); c=1+2*sin(phi)**2
    o=xy(x,y)
    sc=w/1.8; k=h/8.3
    def p(s,v):return o+xy(sc*s,-k*v)
    def hh(s):return b*s+c*s*s
    def hp(s):return p(s,hh(s))
    for i in range(-1,4):
        if i:g.line(p(-.83,i),p(.83,i),GRID,1.25,.35*a)
    g.arrow(p(-.9,0),p(.93,0),SUB,2,.83*a,14)
    g.arrow(p(0,-2.4),p(0,5.5),SUB,2,.74*a,14)
    g.math('t',*(p(.93,0)+xy(18,0)),35,WHITE,a)
    g.math(r'f(p)',*(o+xy(-73,-49)),33,SUB,a*(1-smooth(t,22,23)),halo=3)
    g.math('h(t)',*(p(0,5.5)+xy(-62,13)),35,ICE,a,halo=3)
    g.stroke([hp(s) for s in np.linspace(-.84,.84,100)],ICE,4.5,a)
    d=.74*(1-smooth(t,15,19.8))
    sec=b+c*d
    g.line(p(-.85,-.85*sec),p(.85,.85*sec),GOLD,4,a)
    if d>.02:
        q=hp(d)
        g.line(q,p(d,0),GOLD,2,a,[6,7])
        g.dot(q,7,GOLD,a)
        g.math(r't',*(p(d,0)+xy(0,24)),34,GOLD,a*smooth(d,.02,.18))
    g.dot(o,7,WHITE,a)

def gradient(g,t):
    backdrop(g)
    g.title(1,'梯度','GRADIENT','从同一点出发，往哪走下降最快？',CYAN)
    O,p,pt,A,top=landscape(g,t)
    e=vec(pi/4)
    u=vec(angle(t))
    b=2*(cos(angle(t))+sin(angle(t)))
    s=smooth(t,10,11.15)*(1-smooth(t,59.8,61.15))
    ga=smooth(t,28.9,30.15)*(1-smooth(t,59.8,61.15))
    unit=177-65*smooth(t,23,25.3)
    length=2*sqrt(2)*unit
    if 10<=t<62:
        tanv=vec(3*pi/4)
        g.line(p+tanv*319,p-tanv*282,WHITE,2.8,.75*ga,[12,9])
        if ga:
            g.stroke([p+tanv*26,p+tanv*26+e*26,p+e*26],WHITE,2.6,.85*ga)
            end=p+e*(length*smooth(t,28.9,30.7))
            g.arrow(p,end,CYAN,9,ga,31,True)
            g.math(r'\nabla f(p)',*(end+xy(7,-41)),44,CYAN,ga,halo=6)
        path=span(t,10.2,23.6,.75)
        if path:
            g.line(p-225*u,p+273*u,SUB,2.2,.82*path,[7,8])
            d=.74*(1-smooth(t,15,19.8))
            q=p+d*177*u
            g.dot(q,8,GOLD,path*smooth(d,0,.13))
            la=path*smooth(d,.10,.30)
            g.line(q+xy(-2,-13),q+xy(-7,-42),GOLD,2.2,la)
            g.math(r'p+t\n',*(q+xy(-10,-71)),41,GOLD,la,halo=5)
        a=span(t,34,56,.55)
        if a:
            g.circ(p,unit,WHITE,2,.4*a,dash=[6,10])
            g.arc(p,54,pi/4,angle(t),GOLD,3,a)
            mid=.5*(pi/4+angle(t))
            g.math(r'\theta',*(p+83*vec(mid)),37,GOLD,a*smooth(abs(angle(t)-pi/4),.5,.85),halo=4)
        end=p+unit*u*smooth(t,10,11.2)
        if t<54:
            g.arrow(p,end,GOLD,7,s,25,True)
            if path: g.dot(q,8,GOLD,path*smooth(d,0,.13))
            g.math(r'\n',*(end+37*u+xy(23,17)*(1-smooth(abs(angle(t)-pi/4),.05,.26))),41,GOLD,s,halo=5)
        else:
            v=smooth(t,54,55.1)
            g.arrow(p,p+(unit+(length-unit)*v)*u,blend(GOLD,ORANGE,v),8,s,29,True)
            g.math(r'\n',*(end+37*u),41,GOLD,(1-v)*s,halo=5)
            g.math(r'-\nabla f(p)',*(p+length*u+xy(-68,48)),44,ORANGE,v*s,halo=6)
        g.dot(p,9,WHITE)
        g.math('p',*(p+xy(7,36)),42,WHITE,halo=5)
    if t>=60.55:
        # r'(s) = -∇f(r(s))，由 (1,1/3) 出发。
        a=smooth(t,60.55,61.5)
        T=2.95*smooth(t,61.7,68)
        def path(v):return pt(exp(-2*v),exp(-6*v)/3)
        q=path(T)
        g.stroke([path(v) for v in np.linspace(0,T,120)],DARK,11,.84*a)
        g.stroke([path(v) for v in np.linspace(0,T,120)],ORANGE,6,a)
        g.dot(p,6,WHITE,a)
        g.math('p',*(p+xy(0,32)),42,WHITE,a,halo=4)
        v=path(T+.0005)-q
        v/=max(1e-6,hypot(*v))
        g.arrow(q,q+v*(120*exp(-2*T)),ORANGE,6,a,25,True)
        g.dot(q,10,GOLD,a)
        g.math('O',*(O+xy(-28,29)),40,SUB,a,halo=4)
    # 右侧板书
    a=1-smooth(t,9.1,9.85)
    g.tag('高度函数',y=280,a=a,col=SUB)
    g.eq(r'\Y{x^2+3y^2=\tfrac43}',620,60,1-smooth(t,3.6,4.3))
    g.eq(r'f(x,y)=x^2+3y^2',395,68,a)
    g.eq(r'p=\left(1,\tfrac13\right)',563,55,smooth(t,3.9,5.15)*a)
    g.eq(r'\Y{f(p)=\tfrac43}',700,65,smooth(t,4.6,5.9)*a)
    a=span(t,9.35,23.3,.64)
    if a:
        g.tag('只沿一个方向走',y=227,a=a)
        g.eq(r'h(t)=f(p+t\Y{\n}),\quad \|\Y{\n}\|=1',329,54,a)
        chart(g,t,1414,641,651,405,a)
        g.eq(r'D_{\n}f(p)=\Y{h^\prime(0)}',839,54,a*smooth(t,18.1,19.6))
    a=span(t,22.85,34.6,.62)
    if a:
        g.tag('方向导数与链式法则',y=229,a=a)
        g.eq(r'D_{\n}f(p)=\left.\frac{d}{dt} f(p+t\Y{\n})\right|_{t=0}',357,53,a)
        g.eq(r'=\C{f_x(p)}\,\Y{n_x}+\C{f_y(p)}\,\Y{n_y}',508,54,a*smooth(t,24.9,25.9))
        g.eq(r'=\C{\nabla f(p)}\cdot\Y{\n}',636,60,a*smooth(t,27.55,28.8))
        g.eq(r'\C{\nabla f=(f_x,f_y)=(2x,6y)}',765,50,a*smooth(t,29.1,30.2))
        g.eq(r'\C{\nabla f(p)=(2,2)}',855,49,a*smooth(t,30.7,31.65))
    a=span(t,34.14,54.82,.68)
    if a:
        g.eq(r'D_{\n}f(p)=\C{\|\nabla f(p)\|}\cos\Y{\theta}',238,54,a)
        chart(g,t,1420,527,605,370,a)
        exact=None
        if abs(b)<1e-5:exact='0'
        if abs(b-2*sqrt(2))<1e-5:exact=r'2\sqrt2'
        if abs(b+2*sqrt(2))<1e-5:exact=r'-2\sqrt2'
        cc=readout(g,b,-2*sqrt(2),2*sqrt(2),y=766,w=567,a=a,exact=exact)
        for start,stop,txt in [(38.6,41.9,'同向，升得最快'),(44,47.4,'相切，一阶变化为零'),(49.85,55,'反向，降得最快')]:
            g.tag(txt,y=849,a=a*span(t,start,stop,.5),col=cc,size=38)
    a=smooth(t,54.35,55.13)
    if a:
        g.tag('最陡的下坡方向',y=248,a=a,col=ORANGE,size=40)
        g.eq(r'\Y{\n_{\min}}=\Oa{-\frac{\nabla f(p)}{\|\nabla f(p)\|}}',404,65,a)
        g.eq(r'\nabla f(p)\ne\mathbf 0',558,46,a,SUB)
        g.eq(r'\min_{\|\n\|=1}D_{\n}f(p)=\Oa{-\|\nabla f(p)\|}',739,51,
             a*(1-smooth(t,60.6,61.5)))
        g.eq(r'\rr^\prime(s)=\Oa{-\nabla f(\rr(s))}',730,55,
             smooth(t,61,62)*(1-smooth(t,67,67.8)))
        g.eq(r'\nabla f(0,0)=\mathbf 0',730,58,smooth(t,67.32,68.1),CYAN)
    g.cap(t,GCAPS,72)
