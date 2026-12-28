# a finger of the placenta in the mother's blood. 0-115 the mother's T4 crosses to the child; 110-239 antibodies of Graves disease (red Y) are carried across too
exec(open(HERE+'/lib.py').read()); r=R3(5); from scipy.interpolate import CubicSpline as CS
def cap(p,a,b,ra,rb): p=p-A_(a); d=A_(b)-A_(a); t=np.clip((p@d)/(d@d),0,1); return np.linalg.norm(p-t[:,None]*d,axis=1)-(ra+(rb-ra)*t)
VL=[((-.15,9),(-.1,-.55),1.25,1.42),((-3.9,8),(-3.3,2.9),.75,.80),((3.4,9),(3.55,1.0),.62,.70),((-3.8,-7),(-3.2,-2.5),.8,.72),((3.4,-7),(2.7,-3.7),.8,.70)]
def sd(p): return np.min(np.stack([cap(p,*v) for v in VL]),0)+.035*np.sin(p[:,0]*7)+.035*np.sin(p[:,1]*6.3+p[:,0]*2)
UP=CS(np.linspace(0,1,7),A_([[-.78,9],[-.80,5],[-.78,1.2],[-.12,-1.02],[.62,1.2],[.55,5],[.52,9]],float)); up=UP(np.linspace(0,1,700)); ut=cKDTree(up); s_up=np.r_[0,np.cumsum(np.linalg.norm(np.diff(up,axis=0),axis=1))]; HW=.33
X=np.linspace(-4.3,4.3,520); Z=np.linspace(-7,8,900); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); P=np.column_stack([Xg.ravel(),Zg.ravel()]); d=sd(P); dc=ut.query(P)[0]-HW; dc=np.where(cap(P,*VL[0])<0,dc,9); n=nz(P,1.5,3); n2=nz(P,7,4); th=np.arctan2(P[:,1],P[:,0])
c=mix((.93,.70,.66),(.99,.84,.78),np.clip(.5+.5*n,0,1))*(1+.05*n2)[:,None]; c=paint(c,(n2>1.15),(.44,.22,.42)); sy=d>-.24; c=paint(c,sy,(.86,.48,.54)); w=np.sin(P[:,0]*9.5+P[:,1]*8.7+2*n); c=paint(c,(np.abs(d+.12)<.062)*(w>.15),(.34,.12,.32)); c=paint(c,d>-.035,(.98,.80,.80)); c=paint(c,(np.abs(d+.24)<.02),(.97,.88,.84)); c=paint(c,dc<.10,(.90,.46,.40)); c=paint(c,(np.abs(dc-.05)<.03)*(np.sin(P[:,1]*6+P[:,0]*5)>.55),(.40,.14,.30)); c=paint(c,dc<0,(.50,.11,.12))
Y=np.where(dc<0,.26*np.sqrt(np.clip(-dc/HW,0,1)),0.)-.10*np.sqrt(np.clip(1-(1-np.clip(-d,0,.3)/.3)**2,0,1))*(dc>0); g=grid(520,900); f_=g[(d<0)[g].all(1)]; cmesh('vil',np.column_stack([P[:,0],Y,P[:,1]]),f_,c,vmat('vim',rough=.36,bump=.18,ns=6,coat=.35)); Yb=.02+1.1*np.sqrt(np.clip(1-(1-np.clip(-d,0,1.1)/1.1)**2,0,1)); cmesh('vib',np.column_stack([P[:,0],Yb,P[:,1]]),f_[:,::-1],np.tile(A_([.84,.48,.52]),(len(P),1)),vmat('vic',rough=.4,bump=.3))
me=rbcd(.34); MB=[]; Q=[]
for _ in range(4000):   # mother's red cells flow slowly downward around the fingers
    p=A_([r.uniform(-3.9,3.9),r.uniform(-1.0,2.6),r.uniform(-6.5,7.5)])
    if len(MB)>=64: break
    if (p[1]<.9 and sd(A_([[p[0],p[2]]]))[0]<.45) or any(np.linalg.norm(p-w)<.75 for w in Q): continue
    Q.append(p); MB.append((inst(me),p,r.uniform(0,6,3),r.uniform(0,6)))
fb=rbcd(.20,F_('rbf',(.60,.03,.05),bump=.2,nscale=9,mottled=.2,coat=.2)); LT=s_up[-1]; FB=[(inst(fb),i/46.,r.uniform(-1,1,2),r.uniform(0,6,3)) for i in range(46)]
def onU(s): s=s%LT; return A_([np.interp(s,s_up,up[:,0]),np.interp(s,s_up,up[:,1])])
h4=hormd(4,.05); ig=F_('igg',(.95,.34,.24),coat=.35); GR=[]
for i in range(66):
    t=i<38; e=horm(h4) if t else empty()
    if not t: igg(ig,.40,par=e)
    GR.append((e,t,1 if i%3 else -1,r.uniform(-.4,3.0),r.uniform(),r.normal(0,1,3),i))
FR_=[]
for i in range(900):
    p=A_([r.uniform(-3.7,3.7),r.uniform(-1.5,-1.0),r.uniform(-5.,6.)])
    if sd(A_([[p[0],p[2]]]))[0]>.35 and all(np.linalg.norm(p-w[2])>.75 for w in FR_) and len(FR_)<46:
        t=len(FR_)%2==0; e=horm(h4) if t else empty()
        if not t: igg(ig,.40,par=e)
        FR_.append((e,t,p,r.uniform(0,6,3),r.uniform()))
view=std((.5,-13.0,1.2),(0,0,.45),fs=2.6)
def frame(f):
    for o,p,rt,a in MB: k=f*.05; put(o,p+A_([.22*math.sin(k+a),.10*math.cos(k*.8+a),.25*math.sin(k*.7+a*2)]),rt+f*.013)
    for o,u,v,rt in FB: q=onU((u+f/230.)*LT); put(o,(q[0]+.10*v[0],.02+.05*v[1],q[1]+.05*v[1]),rt+f*.05)
    for e,t,p,rt,u in FR_:
        w=ss(f,92+20*u,122+20*u); dx=0 if t else (1-w)*(5.2 if p[0]>0 else -5.2); put(e,p+A_([dx,0,0])+.12*np.sin(f*.05+rt),(0,rt[1]+.4*math.sin(f*.03+rt[0]),0)); hide(e,not t and w<=0)
    for e,t,sg,z,u,v,i in GR:
        T=92. if t else 104.; k=(f/T+u)%1; b=f-T*k; on=(b<104) if t else (b>112); xw=sg*1.34; a=A_([sg*(2.2+.3*abs(v[0])),-1.0,z+.5*v[2]]); m_=A_([xw,-.66,z+.1*v[2]]); s0=float(s_up[ut.query([sg*.7,z])[1]]); m=onU(s0); cpt=A_([m[0],-.46,m[1]]); q=ss(k,0,.30); w=ss(k,.30,.62); p=a*(1-q)+m_*q if k<.30 else m_*(1-w)+cpt*w
        if k>.62: m=onU(min(s0+(k-.62)*3.4,LT-.01)); p=A_([m[0]+.08*v[0],-.46,m[1]])
        put(e,p,(0,(-sg*1.57 if not t else v[1]*2)+.25*math.sin(f*.05+v[0]*3),0),s=ss(k,0,.08)*(1-ss(k,.92,1))+1e-3); hide(e,not on)
