"""第三节  小叶轮、定向圆盘和环量密度。"""
from stage import *

CCAPS=[
(0,'从 z 轴正端往下看，跟着金色叶片判断小叶轮的转向。'),
(4.7,'离轴越远，速度越大。这里每个点都以相同的角速度转动。'),
(9,'给圆盘选定向上的法线。按右手定则，逆时针绕一圈是正向。'),
(14,'沿圆周走，把每一小段上的切向速度乘以弧长，再全部加起来。'),
(19.6,'圆周上速度大小是 ε，周长是 2πε。环量除以圆盘面积，正好等于 2。'),
(25.6,'圆盘缩小时，比值不变。这个刚体旋转中，旋度的大小是角速度的两倍。'),
(31.3,'把视角转到侧面。青色箭头是旋度，金色箭头是圆盘的单位法向量。'),
(36.2,'转动圆盘，流场保持不变。环量除以面积，测到的是旋度沿法线的分量。'),
(40.8,'法线垂直于转轴时，这个分量为零。流体仍在绕 z 轴转。'),
(46.2,'把法线完全翻过来，圆周的正向也反过来，测得的分量变成 −2。'),
(51.6,'回到水平圆盘。一般的向量场沿圆周走一圈，怎样得到两个偏导数之差？'),
(56.8,'先看水平细条。右边向上走，左边向下走，所以右边的 Q 减去左边的 Q。'),
(61.5,'除以细条面积，留下 Q 沿 x 方向的差商。圆盘缩小时，就得到偏导数。'),
(66.9,'再看竖直细条。下边向右，上边向左，所以是下边的 P 减去上边的 P。'),
(72.3,'这个差的顺序与 y 轴正向相反，所以第二项带负号。'),
(77.2,'两项相加就是旋度的 z 分量。对另两个坐标平面做同样的计算。'),
(82.8,'回到刚才的速度场。用 1 减去 −1，得到的 z 分量是 2。'),
(88.1,'右手四指顺着叶轮的转向弯曲，拇指指向旋度的方向。')]

def rotor(g,o,r,phi,mat,a=1):
    """刚性小叶轮。金色叶片标出初始方位，避免周期对称造成转向错觉。"""
    if a<.001:return
    M=mat[:2,:2]
    g.glow(o,1.35*r,ICE,.20*a)
    for j in range(6):
        angle=phi+j*TAU/6
        d=M@xy(cos(angle),sin(angle))*r
        w=M@xy(-sin(angle),cos(angle))*r
        color=GOLD if j==0 else '#B3DDF2'
        edge=ORANGE if j==0 else '#639BBF'
        g.line(o,o+.76*d,DARK,.081*r,a)
        g.line(o,o+.75*d,color,.052*r,a)
        shape=[o+.44*d-.08*w,o+.94*d-.173*w,o+d-.12*w,
               o+d+.12*w,o+.94*d+.173*w,o+.44*d+.08*w]
        g.poly(shape,DARK,a)
        g.poly(shape,color,(1 if not j else .89)*a)
        g.poly([shape[0],shape[1],shape[2],o+d,o+.44*d],edge,.85*a)
        g.stroke([*shape,shape[0]],color,.019*r,a)
        if j==0:g.glow(o+.88*d,r*.39,GOLD,.47*a)
    g.circ(o,.16*r,DARK,1,a,True)
    g.circ(o,.16*r,GOLD,3.3,a)
    g.circ(o,.075*r,GOLD,1,a,True)

def swirl(g,o,r,t,M,a=1,nrings=5,arrows=1):
    """v=(-y,x,0)，轨迹角度精确为 t+常数，所有半径共用相同角速度。"""
    if a<=.001:return
    A=M[:2,:2]
    for j in range(nrings):
        R=r*(1-.134*j)
        g.ell(o,R,R*M[2,2],ICE,1.85,a*(.27 if j%2 else .40))
        count=12-j
        for i in range(count):
            ang=TAU*i/count+.285*j
            if j%2==0 and arrows:
                d=A@xy(cos(ang),sin(ang))*R
                v=A@xy(-sin(ang),cos(ang))*R
                g.arrow(o+d-.14*v,o+d+.14*v,CYAN,4.45,a*.82*arrows,
                        min(22,R*.12))
            theta=t+ang+.06*sin(247*i)
            k1=.95-.4*cos(87*i+3*j)**2
            for k in range(3):
                u0=theta-.057*k;u1=theta-.057*(k+1)
                g.line(o+R*A@xy(cos(u0),sin(u0)),o+R*A@xy(cos(u1),sin(u1)),
                       ICE,3.7,a*k1*(.83-.28*k))
            g.circ(o+R*A@xy(cos(theta),sin(theta)),3.7,WHITE,1,k1*a,True)

def disk(g,o,r,M,alpha,a=1):
    """法线 n=(sin α,0,cos α)；u×v=n，所以正向与右手规则一致。"""
    u=M[:2]@np.array([cos(alpha),0,-sin(alpha)])
    v=M[:2,1]
    def edge(d):return o+r*(u*cos(d)+v*sin(d))
    ts=np.linspace(0,TAU,151)
    ps=o+r*(np.outer(np.cos(ts),u)+np.outer(np.sin(ts),v))
    g.poly(ps,LILAC,.117*a)
    g.stroke(ps,GOLD,4.7,a)
    for d in (.365,1.945,3.506,5.087):
        q=edge(d)
        g.head(q,edge(d+.01)-q,GOLD,25,a)
    return edge

def spinning_scene(g,t):
    o=xy(500,535)
    tilt=smooth(t,28.8,32.7)
    alpha=pi/2*(smooth(t,35.8,40.5)+smooth(t,43.1,46.65))
    el=(90-58*tilt)*D
    M=project(-34*D*tilt,el)
    end=1-smooth(t,50.5,51.65)
    thin_grid(g,o,78,.65)
    f=(1-.42*smooth(t,8.0,9.9))*end
    swirl(g,o,333,t,M,f)
    if tilt>0:
        for h in (-1,1):
            o1=o+M[:2,2]*h*139
            swirl(g,o1,313,t,M,tilt*.36*end,2,.77)
    wheel=1-smooth(t,7.65,9.15)
    if wheel:rotor(g,o,133,t,M,wheel)
    show=smooth(t,7.7,9.05)*end
    if show>0:
        r=interp(t,(0,245),(20.1,245),(24.5,83),(27.6,83),(31.78,230))
        edge=disk(g,o,r,M,alpha,show)
        top=show*(1-tilt)
        v=vec(134*D)
        g.line(o,o+r*v,WHITE,2.45,top,[8,8])
        g.math(r'\e',*(o+r*.58*v+xy(-16,19)),42,WHITE,top,halo=4)
        g.circ(o,15,DARK,1,top,True)
        g.circ(o,15,GOLD,3,top)
        g.circ(o,5,GOLD,1,top,True)
        g.math(r'\n=\mathbf e_z',*(o+xy(15,53)),39,GOLD,top*smooth(r,90,198),halo=6)
        # 同一切向量上，长箭头是速度，短金色箭头是线元。
        sweep=span(t,10.35,21.7,.85)
        ang=.12+TAU*smooth(t,11.8,18.55)
        q=edge(ang)
        u=vec(ang);v=vec(ang+pi/2)
        if sweep:
            g.arrow(q,q+v*134,CYAN,7,sweep,28,True)
            g.arrow(q-24*u,q-24*u+56*v,GOLD,5.1,sweep,20,True)
            g.dot(q,7,WHITE,sweep)
            g.math(r'\F',*(q+149*v+18*u),40,CYAN,sweep,halo=5)
            g.math(r'\mathrm d\rr',*(q+46*v-66*u),38,GOLD,sweep,halo=5)
        if tilt:
            bottom=o-M[:2,2]*342
            topz=o+M[:2,2]*372
            a=tilt*end
            g.line(bottom,topz,SUB,2.4,a*.72,[8,9])
            g.arrow(o,topz,CYAN,8.5,a,29,True)
            g.math(r'\nabla\times\F',*(topz+xy(-118,9)),43,CYAN,a,halo=5)
            def n(b):return M[:2]@np.array([sin(b),0,cos(b)])
            m=o+259*n(alpha)
            g.arrow(o,m,GOLD,6,a,24,True)
            g.math(r'\n',*(m+xy(35,0)),44,GOLD,a,halo=5)
            g.dot(o,7,WHITE,a)
            if alpha>.05:
                g.stroke([o+80*n(b) for b in np.linspace(0,alpha,55)],GOLD,3,a)
                g.math(r'\alpha',*(o+119*n(alpha/2)),38,GOLD,a*smooth(alpha,.4,.85),halo=4)
    return alpha

def curl_limit(g,a,y=282):
    g.eq(r'\big(\Curl\F(p)\big)\cdot\Y{\n}',y,52,a)
    g.eq(r'=\lim_{\e\to0}\frac{1}{\V{|D_\e|}}\oint_{\partial D_\e}\!\C{\F}\cdot\Y{\mathrm d\rr}',y+134,50,a)

def spinning_text(g,t,alpha):
    a=1-smooth(t,8,8.92)
    if a:
        g.tag('绕 z 轴的刚体旋转',y=260,a=a)
        g.eq(r'\C{\F=(-y,x,0)}',403,65,a)
        g.eq(r'\|\F\|=\sqrt{x^2+y^2}=r',556,54,a*smooth(t,2,3))
        g.eq(r'\omega=\frac{\|\F\|}{r}=\Y{1}\ \mathrm{rad/s}\quad (r>0)',743,57,a*smooth(t,4.2,5.3))
    a=span(t,8.49,30.36,.75)
    if a:
        g.tag('沿正向绕一周的环量',y=225,a=a)
        g.eq(r'\Gamma_\e=\oint_{\partial D_\e}\!\C{\F}\cdot\Y{\mathrm d\rr}',362,58,a)
        g.eq(r'=\C{\e}\cdot\Y{2\pi\e}=2\pi\e^2',525,55,a*smooth(t,14.15,15.5))
        g.eq(r'\frac{\Gamma_\e}{\V{|D_\e|}}'
             r'=\frac{2\pi\e^2}{\V{\pi\e^2}}=\C{2}',698,58,a*smooth(t,18.55,20.3))
        g.eq(r'\C{\nabla\times\F=2\mathbf e_z}=2\omega\,\mathbf e_z',842,50,
             a*smooth(t,24.64,25.94))
    a=span(t,29.9,51.75,.72)
    if a:
        curl_limit(g,a,225)
        g.eq(r'\F=(-y,x,0),\quad\C{\nabla\times\F=2\mathbf e_z}',520,46,a)
        g.eq(r'(\C{2\mathbf e_z})\cdot\Y{\n}=2\cos\Y{\alpha}',623,51,a)
        val=2*cos(alpha)
        exact='2' if val>1.9999 else '-2' if val<-1.9999 else '0' if abs(val)<.0001 else None
        cc=readout(g,val,-2,2,y=782,w=578,a=a,exact=exact)
        for t0,t1,msg in [(30,36.5,'同向，分量最大'),(39.95,43.56,'垂直，分量为零'),
                          (46.28,51.61,'反向，分量变号')]:
            g.tag(msg,y=856,a=a*span(t,t0,t1,.48),col=cc,size=34)

def curl(g,t):
    backdrop(g)
    g.title(3,'旋度','CURL','放入一只小叶轮，它会怎样转？',LILAC)
    if t<51.75:
        alpha=spinning_scene(g,t)
        spinning_text(g,t,alpha)
    if t>=51.1:
        strips(g,t)
    g.cap(t,CCAPS,93)

def one_strip(g,o,r,t,vertical,a):
    """正向圆周上配对的水平/竖直线元。R,L 指右、左，B,T 指下、上。"""
    if a<.001:return
    if not vertical:
        m=xy(1,0);n=xy(0,-1)
        h=.51-.21*smooth(t,57,60)
        labels=(r'Q_L',r'Q_R',r'\Delta x',r'\mathrm dy')
    else:
        m=xy(0,-1);n=xy(-1,0)
        h=.5-.20*smooth(t,67,70)
        labels=(r'P_B',r'P_T',r'\Delta y',r'\mathrm dx')
    def chord(s):
        mid=o+r*s*n
        d=m*r*sqrt(max(0,1-s*s))
        return mid-d,mid+d
    for i in range(-9,10):
        left,right=chord(i*.10)
        g.line(left,right,LILAC,2.4,.39*a)
    A,B=chord(h)
    L1,R1=chord(h-.051)
    L2,R2=chord(h+.051)
    g.poly((L1,R1,R2,L2),LILAC,.40*a)
    for P,Q in ((L1,R1),(L2,R2)):g.line(P,Q,LILAC,2.2,a)
    mid=(A+B)*.5
    orient(g,A+62*n,B+62*n,WHITE,a)
    g.math(labels[2],*(mid+103*n),41,WHITE,a,halo=5)
    g.math(labels[3],*(mid-26*n-60*m),38,LILAC,a,halo=4)
    for sign,point,lbl in [(-1,A,labels[0]),(1,B,labels[1])]:
        col=(ORANGE if sign<0 else CYAN) if not vertical else (CYAN if sign<0 else ORANGE)
        # 保留圆周正向。标出 dy 或 dx 的有向投影，箭头长度为示意。
        g.arrow(point-42*sign*n,point+49*sign*n,col,6.5,a,24,True)
        g.dot(point,6,WHITE,a)
        g.math(lbl,*(point+sign*73*m),42,col,a,halo=5)

def strips(g,t):
    o=xy(500,536)
    r=265-84*smooth(t,62,64.45)+84*smooth(t,65.05,66.8)-74*smooth(t,73.3,76)
    a=span(t,51.25,80.25,.83)
    if a:
        thin_grid(g,o,78,.68*a)
        g.arrow(o+xy(-380,0),o+xy(380,0),SUB,2.5,a*.76,19)
        g.arrow(o+xy(0,339),o+xy(0,-330),SUB,2.5,a*.76,19)
        g.math('x',908,538,40,SUB,a)
        g.math('y',536,212,40,SUB,a)
        g.circ(o,265,GOLD,2,a*.53,dash=[6,10])
        g.circ(o,r,LILAC,1,.1*a,True)
        g.circ(o,r,GOLD,4,a)
        for ang in (.8,2.37,3.94,5.51):
            g.head(o+r*vec(ang),vec(ang+pi/2),GOLD,27,a)
        qa=span(t,55.5,66.59,.75)
        pa=span(t,66.02,77.95,.75)
        one_strip(g,o,r,t,False,qa)
        one_strip(g,o,r,t,True,pa)
        g.circ(o,14,DARK,1,a,True)
        g.circ(o,14,GOLD,3,a)
        g.circ(o,5,GOLD,1,a,True)
        g.math(r'\n=\mathbf e_z',*(o+xy(96,40)),39,GOLD,a,halo=4)
        g.eq(r'\F=(P,Q,R),\qquad\Y{\n=\mathbf e_z}',226,49,a)
        g.eq(r'\Gamma_\e=\oint_{\partial D_\e}(\V{P\dd x}+\I{Q\dd y})',355,53,a)
        g.eq(r'\frac{(\C{Q_R}-\Oa{Q_L})\dd y}{\Delta x\dd y}'
             r'\ \longrightarrow\ \I{\frac{\partial Q}{\partial x}}',539,48,
             smooth(t,56.25,57.7)*a)
        g.eq(r'\frac{(\C{P_B}-\Oa{P_T})\dd x}{\Delta y\dd x}'
             r'\ \longrightarrow\ \V{-\frac{\partial P}{\partial y}}',688,48,
             smooth(t,66.72,68.25)*a)
        g.eq(r'(\nabla\times\F)_z=\I{\frac{\partial Q}{\partial x}}'
             r'\V{-\frac{\partial P}{\partial y}}',835,51,smooth(t,75.34,76.83)*a)
    a=smooth(t,79.8,80.78)
    if a:
        M=project(-30*D,39*D)
        thin_grid(g,o,78,.8*a)
        for z in (-140,140):swirl(g,o+M[:2,2]*z,322,t,M,a*.39,2)
        swirl(g,o,352,t,M,a,4)
        rotor(g,o,145,t,M,a)
        top=o+M[:2,2]*395
        g.arrow(o,top,CYAN,8,a,30,True)
        g.math(r'2\mathbf e_z',*(top+xy(71,3)),46,CYAN,a,halo=5)
        g.eq(r'\F=(P,Q,R)',230,51,a)
        g.eq(r'\nabla\times\F=\begin{pmatrix}'
             r' R_y-Q_z\\[4pt] P_z-R_x\\[4pt] \C{Q_x-P_y}'
             r'\end{pmatrix}',430,57,a)
        g.line((1085,620),(1785,620),GRID,2,.55*a)
        g.eq(r'\F=(-y,x,0)',707,54,a*smooth(t,81.3,82.6))
        g.eq(r'\nabla\times\F=[1-(-1)]\mathbf e_z=\C{2\mathbf e_z}',827,50,
             a*smooth(t,83.5,85.1))
