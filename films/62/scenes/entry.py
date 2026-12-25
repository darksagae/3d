# skin cut open. 0-45 germs enter through a tiny break; 45-85 they reach a vessel; 80-150 plasma cells and lymphocytes gather, vessels swell shut; 120-168 the surface dies: a clean ulcer with a firm edge; 190-239 it heals by itself
exec(open(HERE+'/lib.py').read()); r=R3(5); NX,NZ=520,420; X=np.linspace(-4.2,4.2,NX); U=np.linspace(0,1,NZ); Xg,Ug=np.meshgrid(X,U,indexing='ij'); x,u=Xg.ravel(),Ug.ravel(); q0=np.column_stack([x,u*9]); n=nz(q0,1.2,3); n2=nz(q0,6,4); T0=2.35; XC=.15; ZL=-7.4
def surf(x,f,y=0): c=ss(f,3,12)*(1-ss(f,72,92)); ul=ss(f,118,168)*(1-ss(f,190,236)); w=1.42; d=np.abs(np.hypot(x-XC,y)); return T0+.05*np.sin(x*2.1+y)+.03*np.sin(x*5.3)-.42*c*np.exp(-((x-XC)/.10)**2)-.92*ul*sm(np.clip((w-d)/.34,0,1))+.24*ul*np.exp(-((d-w-.22)/.30)**2),ul
def eth(x,f,ul): d=np.abs(x-XC); return 1.02*(1-ul*sm(np.clip((1.55-d)/.30,0,1)))
def pap(x): return .26*np.abs(np.sin(x*2.9+.4))**.8
S=cmesh('sk',np.zeros((NX*NZ,3)),grid(NX,NZ),np.tile(A_([.9,.6,.5]),(NX*NZ,1)),vmat('skm',rough=.46,bump=.18,ns=5,coat=.2)); NY=60; Yt=np.linspace(0,3.4,NY); Xt,Ym=np.meshgrid(X,Yt,indexing='ij'); TP=cmesh('skt',np.zeros((NX*NY,3)),grid(NX,NY)[:,::-1],np.tile(A_([.62,.38,.26]),(NX*NY,1)),vmat('sks',rough=.5,bump=.35,ns=9,coat=.1))
def draw(f):
    top,ul=surf(x,f); z=top+(ZL-top)*u; d=top-z; e=eth(x,f,ul); b=e*(1+0)+(pap(x)-.13)*np.clip(e/.6,0,1); dd=d-b; c=mix((.80,.46,.42),(.94,.70,.62),np.clip(.5+.45*n+.25*np.sin(z*5+1.6*np.sin(x*.9)+2*n),0,1))*(1+.05*n2)[:,None]; nec=ul*np.clip((1.62-np.abs(x-XC))/.3,0,1); c=paint(c,(d<.26)*nec,(.86,.74,.58)); c=paint(c,np.clip((.9-d)/.7,0,1)*(d>.26)*nec*.45,(.74,.24,.22))
    ep=(dd<0)&(e>.05); k=np.clip(d/np.maximum(b,1e-3),0,1); c=np.where(ep[:,None],mix((.90,.70,.60),(.72,.42,.44),k),c); cx=(x*5.2+.5*np.floor(z*6.2))%1-.5; cz=(z*6.2)%1-.5; c=paint(c,ep*(np.hypot(cx,cz)<.23)*(d>.16),(.34,.13,.32)); c=paint(c,ep*(dd>-.13),(.44,.20,.22)); c=paint(c,ep*(d<.14),(.80,.62,.46)); return z,c,ul
def tsurf(f): t,ul=surf(Xt.ravel(),f,Ym.ravel()); d=np.hypot(Xt.ravel()-XC,Ym.ravel()); c=np.tile(A_([.60,.37,.26]),(NX*NY,1)); w=ul*sm(np.clip((1.60-d)/.30,0,1)); return t,c*(1-w)[:,None]+w[:,None]*A_([.86,.40,.34])
VR=[VRing((-1.35,-.35),.40,seed=1),VRing((1.55,-.15),.36,seed=2),VRing((.20,-1.30),.46,12,seed=3),VRing((-2.5,-1.9),.34,10,seed=4),VRing((2.6,-1.9),.36,10,seed=5)]; RS=[.40,.36,.46,.34,.36]
ME=trepd(.95,.050,8,.020); G=[(inst(ME[0]),i,r.uniform(),r.normal(0,1,3)) for i in range(30)]
pc=[cellm(plasma(.20,i,l=3)) for i in (3,4)]; lc=[cellm(lymphocyte(.17,i,l=3)) for i in (6,7)]; P=pack2(74,(-2.9,2.9),(-2.6,.95),.375,8,ok=lambda p:all(np.hypot(p[0]-v.c[0],p[1]-v.c[2])>R+.34 for v,R in zip(VR,RS)) and min(np.hypot(p[0]-v.c[0],p[1]-v.c[2]) for v in VR[:3])<1.35 and (abs(p[0]-XC)<1.6 or p[1]<.55)); CE=[]
for i,p in enumerate(P): j=int(np.argmin([np.hypot(p[0]-v.c[0],p[1]-v.c[2]) for v in VR])); d=A_([p[0]-VR[j].c[0],p[1]-VR[j].c[2]]); d/=np.linalg.norm(d); CE.append((copy((pc if i%5<3 else lc)[i%2]),p,A_([VR[j].c[0],VR[j].c[2]])+d*RS[j]*1.15,80+r.uniform(0,62),r.uniform(0,6)))
view=std((.5,-13.0,2.6),(0,0,.45),fs=2.8)
def frame(f):
    z,c,ul=draw(f); setv(S,np.column_stack([x,0*x-.0,z])); setc(S,np.clip(c,0,1)); t,ct=tsurf(f); setv(TP,np.column_stack([Xt.ravel(),Ym.ravel(),t])); setc(TP,ct)
    s_=ss(f,84,150)*(1-.75*ss(f,196,239))
    for i,v in enumerate(VR): v.set(s_*(1 if i<3 else .25),f)
    for o,i,u_,v in G:
        t0=-6+34*u_; k=np.clip((f-t0)/34.,0,1); a=A_([XC+1.3*v[0]*.7,-.55,4.3+.6*abs(v[1])]); m_=A_([XC+.02*v[0],-.42,T0-.25]); y1=1.15-1.0*u_; b=A_([XC+.75*v[0],-.26,.75-.9*abs(v[2])]); p=(a*(1-ss(k,0,.5))+m_*ss(k,0,.5))*(1-ss(k,.5,1))+b*ss(k,.5,1); j=i%3; w=ss(f,46+14*u_,78+14*u_); tv=VR[j].c+A_([.18*v[0]*.6,-.22,.18*v[2]*.6]); go=i%2==0
        if go: p=p*(1-w)+tv*w; s=1-ss(f,90+10*u_,104+10*u_)
        else: q=ss(f,60,140); p=p+A_([.5*v[1]*q,0,-.7*abs(v[0])*q]); s=1-.999*ss(f,176+20*u_,200+20*u_)*(i%6!=1)
        turn(o,ME,f,u_); an=math.atan2(-(b[2]-m_[2]),b[0]-m_[0]) if k<1 else v[0]; put(o,p+.03*np.sin(f*.1+v*3),(0,(1.45 if k<.7 else 1.45+.6*v[0]*ss(k,.7,1)),0),s=max(s,1e-3),hide=s<.02 or f<t0-2)
    for e,p,s0,t0,ph in CE: w=ss(f,t0,t0+30); go=ss(f,192+ph*3,214+ph*3)*(.0 if ph<2.2 else 1); q=s0*(1-w)+p*w; put(e,(q[0]+.02*math.sin(f*.1+ph),-.16,q[1]+.02*math.cos(f*.12+ph)),(0,ph+.1*math.sin(f*.05+ph),0),max(1e-3,min(1,w*4)*(1-go))); hide(e,w<=0 or go>.97)
