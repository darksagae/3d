# the eye in its bony socket, seen from the side (front of the face on the left). 0-30 normal; 30-130 muscles and fat swell, eye goes forward, lids pull back; 120-160 the nerve is squeezed
exec(open(HERE+'/lib.py').read()); r=R3(6); EC=A_([-.95,0,.95]); RE=1.30; ZC=.95
hw=lambda x:np.interp(x,[-1.9,-1.2,-.2,1.0,2.2,3.0,3.6],[1.72,1.92,1.86,1.35,.78,.42,.34]); xf=lambda z:np.where(z>ZC,-1.95-.35*np.exp(-((z-3.2)/.7)**2)-.12*(z-3.2).clip(0),-1.85-.45*np.exp(-((z+1.9)/1.1)**2)-.25*(-z-2.).clip(0))
ins=lambda x,z:((np.abs(z-ZC)<hw(x))&(x>-1.95))|(x<xf(z))
def col(x,z,d):
    q=np.column_stack([x,z]); n=nz(q,3,4); dd=np.abs(z-ZC)-hw(x); df=x-xf(z); c=np.tile(A_([.93,.84,.70]),(len(x),1))*(1+.05*n)[:,None]; c=paint(c,(nz(q,7,9)>.35)*(dd>.22)*.55*(df>.75),(.80,.52,.42)); up=z>ZC; c=paint(c,((x-(-.75))/.62)**2+((z-4.0)/.78)**2<1,(.30,.12,.14)); c=paint(c,((x-.1)/1.9)**2+((z+2.75)/1.05)**2<1,(.34,.13,.15)); c=paint(c,(z>ZC+2.6+.18*(x+1.))*(x>.35),(.86,.62,.60)); c=paint(c,(z>ZC+2.6+.18*(x+1.))*(x>.35)*(np.abs(np.sin(x*3.4+1.2*np.sin(z*2.3)))<.13),(.62,.34,.36)); c=paint(c,df<.55+.05*n,(.95,.76,.46)); c=paint(c,df<.17,(.62,.38,.28)); return paint(c,(dd<.07)*(x>-1.6),(.99,.93,.84))
section((-4.4,6.4),lambda x,y:0*x+9.,-7.6,col,y=.15,nx=760,nz_=1200,back=2.4,hole=ins)
bk=np.linspace(0,1,2); bz=cmesh('bk',A_([[-1.95,1.75,-2],[4.4,1.75,-2],[-1.95,1.75,4],[4.4,1.75,4]]),A_([[0,1,3,2]]),np.tile(A_([.50,.26,.20]),(4,1)),vmat('bk',rough=.6,bump=.1))
v,f=ico(6); th=np.arccos(np.clip(-v[:,0],-1,1)); al=np.arctan2(v[:,2],v[:,1]); bulge=.13*np.clip(1-(th/.52)**2,0,1); n=nz(v,3,3); fib=nz(np.column_stack([al*6,th*2]),2.,5); c=np.tile(A_([.95,.92,.88]),(len(v),1)); vsl=(np.abs(np.sin(al*9+1.6*np.sin(th*5+al*3)))<.055)*(th>.62)*(th<1.5); C0=paint(c,vsl*.75,(.80,.22,.18)); C0=paint(C0,th<.46,mix((.24,.12,.06),(.46,.26,.12),np.clip(.5+.6*fib,0,1))); C0=paint(C0,(th<.48)*(th>.43),(.14,.08,.06)); C0=paint(C0,th<.17,(.01,.01,.012)); EY=empty(EC); o=cmesh('eye',v*RE,f,C0,vmat('eym',rough=.14,bump=.03,coat=.8)); o.parent=EY
k=th<.60; co=obj(v*(RE*1.004+bulge)[:,None],f[k[f].all(1)],see('cor',(.92,.96,1.),.14,rough=.04,coat=1.)); co.parent=EY
lm=F_('lid',(.60,.36,.27),bump=.35,nscale=5,coat=.25); lash=F_('lsh',(.03,.02,.02)); 
def lidm(R0,R1,p0,p1): p=np.radians(np.linspace(p0,p1,40)); t=np.radians(np.linspace(14,166,40)); P_,T_=np.meshgrid(p,t,indexing='ij'); sh=lambda R_:(lambda R:np.stack([-np.cos(P_)*np.sin(T_)*R,np.cos(T_)*R,np.sin(P_)*np.sin(T_)*R],-1).reshape(-1,3))(R_+.50*sm((np.abs(np.degrees(P_))-36)/26)); return np.vstack([sh(R1),sh(R0)])
g=grid(40,40); er=A_([39*40+j for j in range(40)]); EDG=np.column_stack([er[:-1],er[1:],er[1:]+1600,er[:-1]+1600]); LF=np.vstack([g,g[:,::-1]+1600,EDG]); LD=[obj(np.zeros((3200,3)),LF if i==0 else LF[:,::-1],lm) for i in (0,1)]; LA=[[inst(tubedr(A_([[0,0,0],[-.10,0,.0],[-.20,0,.05],[-.27,0,.13]]),[.014,.012,.009,.004],lash,6)) for _ in range(17)] for _ in (0,1)]
mus=F_('mus',(.66,.16,.13),bump=.5,nscale=7,coat=.35); MU=[obj(np.zeros((60*25,3)),grid(60,25),mus) for _ in range(3)]
ner=F_('opt',(.96,.88,.62),bump=.25,coat=.35); NV=obj(np.zeros((60*25,3)),grid(60,25),ner)
def swe(o,P,rad,fl=1.): T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.column_stack([-T[:,2],0*T[:,0],T[:,0]]); a=np.linspace(0,2*np.pi,25); setv(o,(P[:,None]+rad[:,None,None]*(np.cos(a)[None,:,None]*N[:,None]+fl*np.sin(a)[None,:,None]*A_([0,1,0]))).reshape(-1,3))
def bez(*p): u=np.linspace(0,1,60)[:,None]; p=A_(p,float); return p[0]*(1-u)**3+3*p[1]*(1-u)**2*u+3*p[2]*(1-u)*u*u+p[3]*u**3
fa=F_('orf',(.99,.80,.36),rough=.28,bump=.08,coat=.45); fb=ball(fa,3,b=.05); FT=[]
for _ in range(9000):
    x=r.uniform(-.2,3.); z=ZC+r.uniform(-1,1)*(hw(x)-.12); y=r.uniform(.35,1.5)
    if np.hypot(x-EC[0],z-EC[2])<RE+.22 or any(np.linalg.norm(A_([x,y,z])-q)<.27 for q,_ in FT): continue
    FT.append((A_([x,y,z]),inst(fb,(x,y,z),s=.2)))
    if len(FT)>150: break
LY=[(lymphocyte(.105,40+i,l=3),i%2,r.uniform(.25,.8),r.uniform(-1,1)) for i in range(18)]
view=std((-3.9,-12.4,1.7),(-.25,0,.62),fs=4.)
def frame(f):
    s=ss(f,26,130); q=ss(f,112,158); dx=-.62*s; E_=EC+A_([dx,0,0]); EY.location=E_; EY.rotation_euler=(0,.02*math.sin(f*.13),0)
    for i,(o,L) in enumerate(zip(LD,LA)):
        sg=1 if i==0 else -1; ed=(20+25*s) if i==0 else -(27+11*s); st=62 if i==0 else -62; V=lidm(RE+.03,RE+.17,st,ed); w=np.clip((np.abs(np.degrees(np.arctan2(V[:,2],-V[:,0])))-44)/16,0,1)[:,None]; setv(o,(V+E_)*(1-w)+(V+EC)*w)
        for j,l in enumerate(L): t=np.radians(32+116*j/16); p=np.radians(ed); put(l,A_([-math.cos(p)*math.sin(t)*(RE+.13+.50*sm((abs(ed)-36)/26)),math.cos(t)*(RE+.13+.50*sm((abs(ed)-36)/26)),math.sin(p)*math.sin(t)*(RE+.13+.50*sm((abs(ed)-36)/26))])+E_,(0 if sg>0 else np.pi,p*.8 if sg>0 else p*.8,0))
    P=[bez(E_+A_([.35,-.15,RE*.985]),E_+A_([1.0,-.2,RE*1.16]),(1.9,-.15,ZC+.85),(3.5,-.05,ZC+.12)),bez(E_+A_([.35,-.15,-RE*.985]),E_+A_([1.0,-.2,-RE*1.16]),(1.9,-.15,ZC-.85),(3.5,-.05,ZC-.12)),bez(E_+A_([.55,.9,.0]),E_+A_([1.5,.9,0]),(2.1,.55,ZC),(3.4,.3,ZC))]; u=np.linspace(0,1,60)
    for o,p in zip(MU,P): swe(o,p,.055+.10*np.sin(np.pi*u)**.8+(.25*np.exp(-((u-.52)/.24)**2)+.05*np.sin(np.pi*u))*s,1.2)
    un=np.linspace(0,1,60); N_=bez(E_+A_([RE*.97,-.1,-.05]),E_+A_([RE+.7,-.25,-.28*(1-s)]),(1.9,-.22,ZC-.12*(1-s)),(4.6,-.1,ZC+.05)); swe(NV,N_,.17-.075*q*np.exp(-((un-.62)/.13)**2))
    for i,(p,o) in enumerate(FT): put(o,p+A_([-.10*s,-.16*s,0]),s=.185*(1+.38*s))
    for c,m,u0,w in LY: t=.0+30+60*abs(w); k=ss(f,t,t+50); p=P[m][int(u0*59)]+A_([.05*w,-.30-.12*s,.22*w*(.5+.5*s)]); c.at(p+A_([.5*(1-k),-.2*(1-k),(-.3 if m==0 else .3)*(1-k)]),(0,f*.02+u0*9,0),sc=max(.01,k)); hide(c.e,k<=.01)
