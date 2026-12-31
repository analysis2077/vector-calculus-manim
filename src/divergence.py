"""第二节  通量，源汇，球内的细柱与偏导数。"""
from stage import *

DCAPS=[
(0,'在原点周围放一个小球。球面上的单位法向量 n 始终指向外侧。'),
(5.3,'把速度投影到外法线上。流出记正，流入记负，再把整个球面加起来。'),
(10,'这里的流体向外散开，穿出球面的净通量为正，中心像一个源。'),
(15.2,'把速度全部反过来。外法线不动，流体向内汇聚，中心就成了汇。'),
(21.6,'匀速流从左边进、右边出。流入量和流出量相等，散度为零。'),
(28,'再看刚才的源。球面上，速度沿外法线的分量等于球的半径。'),
(33.3,'净通量等于法向速度乘球面积。它会随小球的缩小而减小。'),
(38.4,'除以小球的体积，比值恰好一直是 3。这就是这个源的散度。'),
(43.6,'一般地，把球缩到考察点，单位体积净外通量的极限就是散度。'),
(49,'为什么会出现偏导数？先只看 x 分量，把小球切成沿 x 轴的细柱。'),
(54.5,'两端曲面在截面上的投影面积都是 dA。右端流出减去左端流入。'),
(60,'除以细柱体积，截面积消掉，留下 P 沿 x 方向的差商。'),
(65.4,'球越小，各根细柱上的差商就越接近球心处的偏导数。'),
(70.3,'对 y 和 z 方向做同样的计算，再把三份净流量相加。'),
(75.3,'散度是一个数。它的正负告诉我们，这里是净流出还是净流入。')]

def sphere(g,o,r,az=-.55,el=.37,a=1,col=ICE,mesh=1):
    """以正交投影画透明球面，分别处理经纬线的背面和正面。"""
    g.grad(o,r,[(0,col,.22),(.34,col,.093),(.72,col,.054),
                (.93,col,.12),(1,col,.24)],a,(-.42*r,-.5*r))
    mat=project(az,el)
    us=np.arange(0,TAU+.0001,TAU/100)
    ca,sa=np.cos(us),np.sin(us)
    paths=[]
    for d in range(-60,61,30):
        paths.append(np.stack((ca*cos(d*D),sa*cos(d*D),np.full_like(ca,sin(d*D))),axis=1))
    for d in range(0,180,30):
        paths.append(np.stack((ca*cos(d*D),ca*sin(d*D),sa),axis=1))
    for i,pa in enumerate(paths):
        p=pa@mat.T
        fw=(p[:,2]>-.0001)
        stops=np.nonzero(fw[1:]!=fw[:-1])[0]+1
        pts=p[:,:2]*r+o
        for start,end in zip([0,*stops],[*stops,len(us)-1]):
            if end-start<1:continue
            z=fw[start]
            g.stroke(pts[start:end+1],col,1.85 if z else 1.25,
                     (.44 if z else .205)*a*mesh,None if z else [6,7])
    g.circ(o,r,col,3,a*.92)
    g.circ(o,r+1,col,10,a*.073)

def radial(g,o,r,t,sign=1,a=1,focus=0):
    """解 dr/dt=±r，远离中心的流体移动更快。"""
    if a<=.002:return
    col=CYAN if sign>0 else ORANGE
    extent=360
    for i in range(54):
        ang=(i+.12*sin(8*i))*TAU/54
        v=vec(ang)
        phase=(.454163*i*i+.378*i+.59*sign*t)%1
        for j in range(3):
            d=26*exp(((phase+j)/3)*log(402/26))
            amp=a*clamp((d-26)/68)*clamp((extent-d)/60)*(.47+.52*sin(i*16)**2)
            if amp<.002:continue
            head=o+d*v
            g.line(o+d*(1-sign*.11)*v,head,col,2.1,amp*.68)
            g.circ(head,2.8,col,1,amp,True)
    for i in range(14):
        ang=(i*360/14+3)*D
        v=vec(ang)
        amp=.19 if i==1 and t<45 else 1
        if sign<0: start=r; end=r*.57
        else: start=r;end=r*1.42
        g.arrow(o+start*v,o+end*v,col,5.5,a*amp,min(25,r*.13),True)
        g.circ(o+start*v,4,col,1,a*amp,True)

def stream(g,o,r,t,a=1):
    # 匀速通过小球；蓝绿色和珊瑚色标注表面通量符号。
    if a<=.002:return
    for i in range(-4,5):
        yy=i*69+16
        L=sqrt(max(0,r*r-yy*yy))
        g.line(o+xy(-406,yy),o+xy(412,yy),ICE,2,a*.16)
        for j in range(6):
            x=((t*185+i*871.53+j*152)%912)-456
            a1=a*clamp((451-abs(x))/95)
            g.line(o+xy(x-30,yy),o+xy(x,yy),ICE,3.2,.64*a1)
            g.circ(o+xy(x,yy),3.3,WHITE,1,a1,True)
        if abs(yy)<=r-25:
            g.arrow(o+xy(-L-53,yy),o+xy(-L+53,yy),ORANGE,5.2,a,22,True)
            g.arrow(o+xy(L-53,yy),o+xy(L+53,yy),CYAN,5.2,a,22,True)
        else:
            for xx in (-230,230):g.arrow(o+xy(xx-56,yy),o+xy(xx+50,yy),ICE,4,.84*a,18)
    g.arc(o,r,pi/2,1.5*pi,ORANGE,5,a)
    g.arc(o,r,-pi/2,pi/2,CYAN,5,a)
    g.txt('流入',o[0]-315,o[1]-205,37,ORANGE,a,bold=True,halo=6)
    g.txt('流出',o[0]+315,o[1]-205,37,CYAN,a,bold=True,halo=6)

def local_ball(g,t):
    o=xy(500,536)
    eps=interp(t,(0,1),(32.8,1),(37,.6),(38.6,.6),(42.3,.20),(46,.20),(49,1.12))
    r=233*eps
    focus=smooth(t,31,33)*(1-smooth(t,43.4,44.5))
    start=1-smooth(t,14.73,15.47)
    inward=span(t,14.88,21.67,.65)
    passing=span(t,21,27.98,.72)
    source=smooth(t,27.35,28.1)*(1-smooth(t,43.25,44.3))
    col=blend(ICE,ORANGE,inward*.85)
    thin_grid(g,o,78,.72)
    g.circ(o,233,ICE,2,focus*.5,dash=[7,11])
    sphere(g,o,r,-.66+.11*sin(.34*t),.37+sin(t*.45)*.036,1,col)
    radial(g,o,r,t,1,start+source)
    radial(g,o,r,t,-1,inward)
    stream(g,o,r,t,passing)
    if t<21.5 or t>27.3:
        a=start+inward+source
        v=vec(29*D)
        end=o+r*v
        g.arrow(end,end+114*v,GOLD,5.3,a,24,True)
        g.dot(end,6,GOLD,a)
        g.math(r'\n',*(end+155*v),45,GOLD,a,halo=5)
        v=vec(146*D)
        g.line(o,o+r*v,WHITE,2.75,a*.9,[9,8])
        g.math(r'\e',*(o+r*.59*v+xy(-10,-19)),45,WHITE,a,halo=5)
    g.dot(o,7,WHITE,1-passing)
    g.math('p',*(o+xy(12,37)),39,WHITE,1-passing,halo=4)
    if focus:
        g.math(r'\e=',449,856,51,WHITE,focus,halo=4)
        g.number(f'{eps:.2f}',555,856,49,GOLD,focus)
    return o,r

def chords(g,o,r,t,k,al,detail):
    # 坐标轴平行的细柱，两端在球面上，投影面积相等。
    M=project(-29*D,25*D)[:2]
    ea,eb,ec=M[:,k],M[:,(k+1)%3],M[:,(k+2)%3]
    color=XYZ[k]
    u=ea/hypot(*ea); v=xy(-u[1],u[0])
    def pair(y,z):
        x=sqrt(max(0,1-y*y-z*z))
        mid=o+r*(y*eb+z*ec)
        return mid-r*x*ea,mid+r*x*ea
    for i in range(-4,5):
        for j in range(-4,5):
            y,z=i*.22,j*.22
            if y*y+z*z>.94:continue
            P,Q=pair(y,z)
            seq=smooth(t,48.7+(j+4)*.15,49.75+(j+4)*.15)
            alpha=(.33 if i in (-3,0,3) else .17)*al*seq
            g.line(P,Q,color,1.9,alpha)
    for sign in (-1,1):
        B=o+sign*r*ea*1.43
        if sign>0:
            g.arrow(o,B,color,3,.84*al,22,True)
            g.math('xyz'[k],*(B+u*30),43,color,al,halo=5)
        else:g.line(o,B,color,2,.62*al,[10,8])
    if not detail or al<.001:return
    h=-.29
    z0=.535-.16*smooth(t,51.8,54.1)
    y0=h
    A,B=pair(y0,z0)
    mid=(A+B)*.5
    # 为便于看清，把微元的宽度放大显示
    w=.098
    coords=[(y0+iy*w,z0+iz*w) for iy,iz in ((-1,-1),(1,-1),(1,1),(-1,1))]
    ends=[pair(*yz) for yz in coords]
    left,right=zip(*ends)
    for i in range(4):
        j=(i+1)%4
        g.poly([left[i],left[j],right[j],right[i]],ICE,.19*al)
        g.line(left[i],right[i],ICE,2.2,.91*al)
    for face in [left,right]:
        g.poly(face,GOLD,.65*al)
        g.stroke([*face,face[0]],GOLD,2.6,al)
    show=al*smooth(t,51.1,52.2)
    cross=[(l+b)*.5 for l,b in ends]
    g.poly(cross,GOLD,.49*show)
    g.stroke([*cross,cross[0]],GOLD,3,show)
    g.line(mid-xy(0,20),mid-xy(0,92),GOLD,2.6,show)
    g.math(r'\mathrm d A',*(mid-xy(0,124)),44,GOLD,show,halo=4)
    m=al*smooth(t,58.25,59.3)
    for q in (A,B):
        g.line(q+30*v,q+129*v,SUB,1.7,.82*m,[5,6])
    orient(g,A+124*v,B+124*v,WHITE,m)
    g.math(r'\Delta x',*(mid+165*v),41,WHITE,al*smooth(t,58.25,59.3),halo=5)
    g.arrow(A-119*u,A,ORANGE,6,show,24,True)
    g.arrow(B,B+144*u,CYAN,6,show,24,True)
    g.math(r'P_-',*(A-82*u-47*v),47,ORANGE,show,halo=5)
    g.math(r'P_+',*(B+81*u-50*v),47,CYAN,show,halo=5)

def div_limit(g,y,a):
    g.eq(r'\Div\F(p)=\lim_{\e\to0}\frac{1}{\Y{|B_\e(p)|}}'
         r'\iint_{\partial B_\e(p)}\!\!\C{\F\cdot\n}\dd S',y,50,a,mw=872)

def divergence(g,t):
    backdrop(g)
    g.title(2,'散度','DIVERGENCE','小球里的流体，流出多还是流入多？',ICE)
    if t<49:
        local_ball(g,t)
    else:
        o=xy(500,536)
        r=261-99*smooth(t,64.7,68.4)+83*smooth(t,68.7,70.5)
        thin_grid(g,o,78,.72)
        sphere(g,o,r,-29*D,25*D,1,ICE,.63)
        g.circ(o,261,ICE,2,span(t,64,70.3,.8)*.44,dash=[6,11])
        for k,(u,w) in enumerate([(48.71,70.78),(70,73.16),(72.5,76.05)]):
            a=span(t,u,w,.74)
            if a>0:chords(g,o,r,t,k,a,k==0)
        g.dot(o,7,WHITE)
        g.math('p',*(o+xy(0,38)),41,WHITE,1-span(t,57.9,70.7),halo=4)
        vals=smooth(t,75.2,76.2)
        radial(g,o,r,t,1,vals*.90)
    a=1-smooth(t,27.36,28.05)
    if a:
        g.tag('穿过球面的净外通量',y=238,a=a)
        g.eq(r'\Phi_\e=\iint_{\partial B_\e(p)}\!\F\cdot\Y{\n}\dd S',370,58,a)
        t0=1-smooth(t,8.7,9.45)
        g.eq(r'\Y{\n}\ \perp\ \partial B_\e(p)',579,57,t0)
        g.tag('外法线方向为正',y=740,a=t0,col=GOLD,size=38)
        for j,(s,e,f,z,v,label,c) in enumerate([
            (8.98,15.15,r'\F=(x,y,z)',r'\F\cdot\n=\e>0',r'\nabla\cdot\F=3','源',CYAN),
            (15.01,21.5,r'\F=(-x,-y,-z)',r'\F\cdot\n=-\e<0',r'\nabla\cdot\F=-3','汇',ORANGE),
            (21.37,28.05,r'\F=(1,0,0)',r'\Phi_\e=0',r'\nabla\cdot\F=0','进出平衡',ICE)]):
            show=span(t,s,e,.61)
            if show:
                g.eq(f,548,53,show)
                g.eq(z,663,50,show,c)
                g.txt(label,1192 if j!=2 else 1179,813,54 if j!=2 else 42,c,show,bold=True)
                g.line((1295,783),(1295,843),GRID,2.8,show)
                g.eq(v,815,57,show,c,x=1544,mw=443)
    a=span(t,27.55,43.92,.7)
    if a:
        g.tag('球心在原点',y=230,a=a)
        g.eq(r'\F=(x,y,z),\quad \F\cdot\n=\C{\e}',344,54,a)
        g.eq(r'\Phi_\e=\C{\e}\cdot 4\pi\e^2=\C{4\pi\e^3}',496,55,a*smooth(t,30.1,31.3))
        g.eq(r'\Y{|B_\e|=\tfrac43\pi\e^3}',631,57,a*smooth(t,33.7,34.8))
        g.eq(r'\frac{\C{\Phi_\e}}{\Y{|B_\e|}}'
             r'=\frac{\C{4\pi\e^3}}{\Y{\tfrac43\pi\e^3}}=\C{3}',794,60,a*smooth(t,36.7,38.3))
    a=span(t,43.45,49.4,.62)
    if a:
        g.tag('净外通量除以体积',y=293,a=a)
        g.eq(r'\Div\F(p)=\lim_{\e\to0}\frac{\C{\Phi_\e}}{\Y{|B_\e(p)|}}',481,59,a)
        g.eq(r'\C{\Phi_\e}=\iint_{\partial B_\e(p)}\!\F\cdot\n\dd S',712,57,a)
    a=span(t,49.22,70.22,.63)
    if a:
        g.eq(r'\F=(\I{P},\Y{Q},\V{R})',241,57,a)
        g.tag('只计算沿 x 轴的流量',y=359,a=a,col=ICE)
        g.eq(r'\mathrm d\Phi_x=(\C{P_+}-\Oa{P_-})\Y{\dd A}',480,52,a*smooth(t,52.9,54.25))
        g.eq(r'\mathrm d V=\Delta x\Y{\dd A}',610,52,a*smooth(t,57.7,59.0))
        g.eq(r'\frac{\mathrm d\Phi_x}{\mathrm d V}='
             r'\frac{\C{P_+}-\Oa{P_-}}{\Delta x}',770,54,a*smooth(t,60,61.4),x=1313,mw=560)
        g.eq(r'\ \longrightarrow\ \I{\frac{\partial P}{\partial x}(p)}',770,54,
             a*smooth(t,64.1,65.28),x=1695,mw=284)
    a=smooth(t,70.10,70.71)
    if a:
        g.tag('三个方向的净外通量相加',y=237,a=a)
        g.eq(r'\F=(\I{P},\Y{Q},\V{R})',343,53,a)
        g.eq(r'\nabla\cdot\F=\I{\frac{\partial P}{\partial x}}'
             r'+\Y{\frac{\partial Q}{\partial y}}+\V{\frac{\partial R}{\partial z}}',507,59,a)
        g.line((1073,639),(1797,639),GRID,2,.41*a)
        div_limit(g,771,smooth(t,73.3,74.6))
    g.cap(t,DCAPS,81)
