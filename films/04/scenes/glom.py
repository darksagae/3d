# one filter of the kidney. MODE renin: 0-40 normal flow, 40-90 pressure in the first artery falls, 60-200 its special cells release renin (160-199 loop); scar: 0-180 the artery wall thickens and the filter shrinks to a scar
MD=os.environ.get('MODE','renin'); SC=MD=='scar'; r=R3(11); from scipy.interpolate import splprep,splev
def spl(P,n): t,_=splprep(A_(P,float).T,s=0,k=3); return A_(splev(np.linspace(0,1,n),t)).T
cap=vmat('cap',rough=.38,bump=.16,ns=5,coat=.4,mott=.06); LO=[]; R0=1.45; IN=A_([-.38,0,-1.25]); OUT=A_([.42,0,-1.22])
for i in range(13):      # capillary loops: each leaves the first artery and returns to the second
    d=r.normal(0,1,3); d[2]=abs(d[2])*.8-.15; d[1]=-abs(d[1])*.9+.15; d/=np.linalg.norm(d); e=np.cross(d,r.normal(0,1,3)); e/=np.linalg.norm(e); q=[IN,IN*.45+d*.35+e*.45]+[d*(1.15+.18*math.cos(j*2.1+i))+e*.62*math.cos(j*1.25+i)+np.cross(d,e)*.50*math.sin(j*1.6+i*2) for j in range(4)]+[OUT*.45+d*.4-e*.45,OUT]
    P=spl(q,70); o=cmesh(f'lp{i}',np.zeros((70*13,3)),grid(70,13),np.tile(A_([.80,.24,.19]),(70*13,1)),cap); LO.append((o,P,.165+.02*r.normal(),r.uniform(0,1,3)))
def tb(P,rad,n=13):
    T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; N=np.cross(T,[.13,.97,.21]); N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; B=np.cross(T,N); a=np.linspace(0,2*np.pi,n); rad=np.broadcast_to(rad,len(P)); return (P[:,None]+rad[:,None,None]*(np.cos(a)[None,:,None]*N[:,None]+np.sin(a)[None,:,None]*B[:,None])).reshape(-1,3)
# capsule, opened to the front, leading to the tubule at the top
capm=F_('bow',(.86,.62,.50),bump=.2,nscale=3,coat=.3); th=np.linspace(0,np.pi,60); CP=[]
u=np.linspace(-.10,np.pi+.10,70); w=np.linspace(0,1,60); U,Wg=np.meshgrid(u,w,indexing='ij')
def capsule(R,s):
    pol=.22+(np.pi-.22-.30)*Wg; x=np.sin(pol)*np.cos(U); y=np.sin(pol)*np.sin(U); z=np.cos(pol); return np.stack([R*x,R*y,R*z],-1).reshape(-1,3)*s
C1=obj(capsule(2.05,1),grid(70,60),capm); C2=obj(capsule(2.22,1),grid(70,60)[:,::-1],capm); RM=[obj(np.zeros((120,3)),grid(60,2)if k else grid(60,2)[:,::-1],capm) for k in (0,1)]
def rims(s):
    for k,o in enumerate(RM): a=capsule(2.05,s).reshape(70,60,3)[-k]; b=capsule(2.22,s).reshape(70,60,3)[-k]; setv(o,np.stack([a,b],1).reshape(-1,3))
tm=F_('tub',(.84,.66,.42),bump=.3,nscale=4,coat=.25)
PT=spl([(0,.45,2.0),(.1,.5,2.5),(.55,.6,2.95),(1.5,.6,3.1),(2.6,.7,3.3),(4.2,.8,3.6)],60); TT_=obj(np.zeros((60*19,3)),grid(60,19),tm)
MDn=spl([(-4.2,1.0,-3.1),(-2.2,.75,-2.75),(-.5,.45,-2.25),(.0,.42,-2.16),(.6,.5,-2.3),(2.2,.8,-2.9),(4.2,1.1,-3.3)],90); tube(MDn,.40,tm,20); mdn=F_('mdc',(.52,.30,.56),bump=.3,coat=.3); mb=ball(mdn,3,(.115,.10,.15)); [inst(mb,(x,.12,-1.90-.35*abs(x)**1.5*.25)) for x in np.linspace(-.40,.40,5)]
# the two small arteries, opened along the front
PA_=spl([(-4.6,.0,-2.0),(-3.2,0,-1.75),(-2.1,0,-1.55),(-1.2,0,-1.45),(-.38,0,-1.25)],90); PE=spl([(.42,0,-1.22),(1.2,0,-1.45),(2.2,0,-1.75),(3.4,0,-1.95),(4.6,0,-2.1)],70)
im=F_('ai',(.78,.30,.24),bump=.25,coat=.35); om=F_('ao',(.62,.20,.17),bump=.35,nscale=5,mottled=.25); hm=F_('hy',(.88,.48,.50),bump=.12,coat=.4)
class Half:
    def __init__(s,P): s.P=P; n=len(P); s.n=n; g=grid(n,30); s.i=obj(np.zeros((n*30,3)),g,im); s.o=obj(np.zeros((n*30,3)),g[:,::-1],om); s.r=[obj(np.zeros((n*2,3)),grid(n,2) if k else grid(n,2)[:,::-1],hm if SC else om) for k in (0,1)]
    def set(s,R,W):
        P=s.P; T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.column_stack([-T[:,2],0*T[:,0],T[:,0]]); Y=A_([0,1.,0]); a=np.linspace(0,np.pi,30); f=lambda q:(P[:,None]+q[:,None,None]*(np.cos(a)[None,:,None]*N[:,None]+np.sin(a)[None,:,None]*Y)).reshape(-1,3); setv(s.i,f(R)); setv(s.o,f(R+W)); s.R=R; s.N=N
        for k,o in zip((1,-1),s.r): setv(o,np.stack([P+k*N*R[:,None],P+k*N*(R+W)[:,None]],1).reshape(-1,3))
    def at(s,u): i=u*(s.n-1); j=min(int(i),s.n-2); g=i-j; return s.P[j]*(1-g)+s.P[j+1]*g,s.N[j],float(s.R[j])
AF,EF=Half(PA_),Half(PE); me=rbcd(.155); rb=[(inst(me),k,j/n,r.uniform(-.7,.7),r.uniform(0,.8),r.uniform(0,6,3)) for k,n in ((0,46),(1,34)) for j in range(n)]
gc=F_('jgc',(.80,.52,.44),bump=.25,coat=.3); gb=ball(gc,4,(.27,.24,.22),b=.06); gd=ball(F_('rng',(.98,.68,.16),coat=.5,mottled=.05),2,(.036,)*3); JG=[]; TAN=lambda j:(PA_[j+1]-PA_[j])
for k,(u,sg) in enumerate(((.70,-1),(.79,-1),(.88,-1),(.72,1),(.82,1))):
    e=empty(); inst(gb,par=e); [inst(gd,A_([r.uniform(-.17,.17),-.17-.03*r.uniform(),r.uniform(-.13,.13)]),par=e) for _ in range(16)]; JG.append((e,u,sg))
rn=blob(glow('ren',(1.,.70,.12),.6),4,.055,5,l=2); RN=[(inst(rn),i%5,(i+.5)/70.,r.normal(0,1,3)) for i in range(70)]
view=std((.8,-13.2,2.4),(0,0,-.10),lens=39,fs=5.); cyc.area('fr',(0,-9,1),(0,0,0),6,360,(1,.93,.88))
collagen(26,(-8,8),(3.2,6.5),(-7,7),4,r=(.03,.09),col=(.42,.24,.20))
def frame(f):
    k=ss(f,10,175) if SC else 0.; q=ss(f,40,90) if not SC else 0.; s=1-.40*k; flow=1-.25*q
    for i,(o,P,rad,ph) in enumerate(LO):
        kk=float(np.clip(k*1.5-.5*ph[0],0,1)); Q=P*(1-.42*kk)+A_([0,0,-.42*kk]); edge=np.minimum(np.linspace(0,1,70)*8,(1-np.linspace(0,1,70))*8).clip(0,1); pu=.012*math.sin(2*np.pi*f/40.)*(1-k); setv(o,tb(Q,(rad*(1+.35*kk)-.05*q*rad+pu)*(.6+.4*edge)))
        V=tb(P,rad); c=np.tile(A_([.80,.24,.19]),(len(V),1))*(1+.06*nz(V,2.5,i))[:,None]; setc(o,paint(c,kk*.93,(.80,.64,.58)))
    sc=1-.30*k; setv(C1,capsule(2.05,sc)+A_([0,0,-.30*k])); setv(C2,capsule(2.22+.16*k,sc)+A_([0,0,-.30*k])); 
    for kk_,o in enumerate(RM): a=capsule(2.05,sc).reshape(70,60,3)[-kk_]; b=capsule(2.22+.16*k,sc).reshape(70,60,3)[-kk_]; setv(o,np.stack([a,b],1).reshape(-1,3)+A_([0,0,-.30*k]))
    setv(TT_,tb(PT-A_([0,0,1.])*((2.0*(1-sc)+.30*k)*(1-np.linspace(0,1,60)**1.5))[:,None],.42*(1-.30*k),19))
    ua=np.linspace(0,1,90); R=(.36-.10*q-.21*k+.014*math.sin(2*np.pi*f/40.)*(1-k))*(1-.25*sm((ua-.85)/.15)); W=.13+.25*k*(1-.3*sm((ua-.85)/.15)); AF.set(R,W+0*ua); EF.set(np.full(70,.27-.06*k),np.full(70,.10+.05*k))
    adv=(f/40.*(2 if 1 else 0)) if not SC else (f/40.*2-k*0)
    # the cells slow down as the opening narrows: way = integral of the speed
    if SC: adv=sum((1-.72*ss(g,10,175)) for g in range(int(f)))/20.
    for o,wh,u,v,d,rt in rb:
        V_=AF if wh==0 else EF; n=46 if wh==0 else 34; t=(u+adv*(4. if wh==0 else 3.)/n)%1.; p,N,Rr=V_.at(t); lim=max(.0,Rr-.13); p=p+N*lim*v; put(o,(p[0],.05+lim*d,p[2]),rt+t*20,s=min(1.,12*t+.01,12*(1-t)+.01)*(1. if Rr>.17 else max(.62,Rr/.17)))
    for e,u,sg in JG: j=int(u*89); N=AF.N[j]; p=AF.P[j]+sg*N*(AF.R[j]+W[j]+.15); put(e,(p[0],-.02,p[2]),(0,-math.atan2(TAN(min(j,87))[2],TAN(min(j,87))[0]),0),s=1-.25*k)
    for o,i,u,v in RN:
        e,ug,sg=JG[i]; t=(u+f/80.)%1.; born=f-t*80.; on=born>58; g=t; p0=A_(e.location)+A_([.12*v[0],-.24,.08*v[2]]); a_=sm(g/.30); tt=min(1.,ug+.02+(.98-ug)*sm((g-.12)/.5)); p1,N,Rr=AF.at(tt); p1=p1+N*Rr*.45*np.clip(v[1],-1,1); p=p0*(1-a_)+A_([p1[0],-.22,p1[2]])*a_
        if g>.62: h=(g-.62)/.38; p=p+A_([.9*h+.3*v[0]*h,-1.15*sm(h*2)*(1.),1.5*h+.4*v[2]*h])
        put(o,p,v*3+f*.05,s=max(1e-3,min(1.,t*12,(1-t)*8)),hide=SC or not on)
