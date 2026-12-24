# Anopheles on the skin: lands (0-50), the needles go in, she fills with blood (60-160). NET=1: a net stops her
import random
NET=bool(os.environ.get('NET')); bd=F_('mbd',(.13,.09,.07),rough=.5,bump=.5,nscale=7,mottled=.4,coat=.25); ab_=F_('mab',(.20,.13,.10),rough=.45,bump=.4,nscale=6,mottled=.4,coat=.3); ey=F_('mey',(.03,.05,.04),rough=.2,coat=.8); lg=F_('mlg',(.09,.06,.05),rough=.5); wg=see('mwg',(.62,.60,.56),.26); e=empty()
def sp(m,p,s,r=(0,0,0),b=.04): return inst(ball(m,4,s,b=b,fr=6),p,r,par=e)
sp(bd,(0,0,0),(.62,.40,.44)); sp(bd,(.78,0,-.10),(.24,.23,.23)); [inst(ball(ey,3),(.84,y,-.05),s=.155,par=e) for y in (-.15,.15)]
t_=np.linspace(0,1,60); AB=inst(tubedr(np.column_stack([-.45-2.0*t_,0*t_,.05+.62*t_]),.235*(np.sin(np.pi*np.clip(t_*.93+.06,0,1))**.45)*(1+.07*np.sin(t_*50)),ab_,20),par=e); red=F_('mred',(.52,.02,.02),coat=.4); ABR=inst(tubedr(np.column_stack([-.75-1.35*t_,0*t_,.10+.45*t_]),.36*np.sin(np.pi*t_)**.5+.01,red,20),par=e)
pb=tube([[.94,0,-.20],[1.25,0,-.62],[1.55,0,-1.10]],.035,lg,8,e); st_=inst(tubed([[0,0,0],[.36,0,-.57],[.70,0,-1.10]],.014,F_('sty',(.55,.30,.16)),6),(1.25,0,-.62),par=e)
for y in (-.10,.10): tube([[.94,y,-.14],[1.2,y*1.8,-.44],[1.42,y*2,-.80]],.026,lg,6,e); tube([[.92,y,.02],[1.15,y*2.6,.12],[1.40,y*4.,.10]],.012,lg,5,e)
LE=[]
for s_ in (-1,1):
    for k,(x0,x1,x2,h) in enumerate(((.35,1.05,1.75,.55),(.05,.05,.15,.75),(-.25,-1.05,-2.25,.95))): tube([[x0,s_*.25,-.25],[(x0+x1)/2,s_*.95,h*.75],[x1,s_*1.55,h*.55],[(x1+x2)/2,s_*1.95,-.35],[x2,s_*2.25,-1.12 if k<2 else .95],[x2+(.25 if k==0 else -.3),s_*2.45,-1.14 if k<2 else 1.35]],.030,lg,7,e)
WI=[]
for s_ in (-1,1):
    u=np.linspace(0,1,40); L=2.5; wv=[]; wd=.40*np.sin(np.pi*u**.75)**.7; V=np.vstack([np.column_stack([-u*L,wd*.35,0*u]),np.column_stack([-u*L,-wd,0*u])]); F2=[[i,i+1,i+41,i+40] for i in range(39)]; o=inst(data(V,F2,wg),(.05,s_*.18,.40),par=e); vn=lg; 
    for k in (-.8,-.35,.1): tb=inst(tubed(np.column_stack([-u*L*.97,wd*k,0*u+.004]),.011,vn,5),(.05,s_*.18,.40),par=e); WI.append((tb,s_))
    WI.append((o,s_))
SK=lambda x,y:-1.15+.05*np.sin(2*x+y)+.03*np.sin(5*x-3*y); vs=F_('vs',(.70,.07,.06),coat=.4)
if not NET:
    def col(x,z,d):
        jn=.62+.14*np.sin(3.1*x); c=np.tile(A_([.62,.34,.24]),(len(x),1))*(1+.06*nz(np.column_stack([x,z]),4,3)[:,None]); c=paint(c,d<jn,(.44,.20,.13)); c=paint(c,(d<jn)*(np.sin(x*17+np.floor(d*8)*2.1)*np.sin(d*25)>.72),(.22,.07,.09)); return paint(c,d<.10,(.52,.32,.22))
    section((-6.5,6.5),SK,-6.2,col,y=-1.0,back=6,topf=lambda x,y,z:np.tile(A_([.40,.21,.14]),(len(x),1))*(1+.10*nz(np.column_stack([x,y]),6,2)[:,None]),hole=lambda x,z:np.abs(z+2.75)<.50); TU=Tube(x=(-7,7),z=-2.75,y=-1.0,wall=.07,n=16,Rc=.17,sp=1.2,q=.8); X_=1.62
else:
    nt=F_('net',(.62,.72,.80),rough=.6,bump=.1,coat=.05); [tube([[x,-1.6,-7],[x+.05,-1.6+.12*math.sin(x),0],[x,-1.6,7]],.022,nt,5) for x in np.arange(-6,6.1,.42)]; [tube(np.column_stack([np.linspace(-6,6,30),-1.6+.12*np.sin(np.linspace(-6,6,30)),np.full(30,z)]),.022,nt,5) for z in np.arange(-7,7.1,.42)]
view=std((1.6,-11.6,2.8),(.15,0,-.8),fs=2.2,bg=(.010,.016,.034)); cyc.area('moon',(-9,4,10),(0,0,0),5,900,(.55,.70,1))
def frame(f):
    if NET: u=ss(f,0,40); bb=ss(f,46,60); fall=ss(f,60,120); put(e,(-5.5*(1-u)*.8-.2-1.2*bb*.4,3.2*(1-u)-.10+.7*bb,2.4*(1-u)+.6-7.5*fall**1.7),(.2+2.4*fall,-.1-1.8*fall,-1.2+.5*fall)); fl=1-ss(f,56,70)
    else:
        u=ss(f,0,46); put(e,(-4.2*(1-u),.35,3.6*(1-u)),(0,-.10*(1-u),0)); fl=1-ss(f,44,52); st_.location.z=-.62+.95*(1-ss(f,56,76)); st_.location.x=1.25-.60*(1-ss(f,56,76)); g=ss(f,80,160); ABR.scale=(1,.25+.95*g,.25+.95*g); ABR.hide_render=g<.12; TU.set(lambda x:.46+0*x,f)
    if NET: ABR.scale=(.01,)*3
    for o,s_ in WI: o.rotation_euler=(s_*(.9*math.sin(f*2.3)*fl+.12),0,s_*(-.25-.75*fl))
