# a torn small vessel: blood runs out, platelets stick to the collagen at the torn end, then fibrin threads bind them. 0..180
XE=1.0; collagen(120,(-8,8),(1.7,5),(-6.5,6.5),4); [collagen(1,(q_,8),(-.4,1.6),(-2.4,2.4),70+i,r=(.025,.055)) for i,q_ in enumerate(np.random.default_rng(2).uniform(1.2,3.2,44))]; r=R3(5); view=std((1.0,-12.6,2.4),(.35,0,0))
xs=np.linspace(-8,XE,120); a_=np.linspace(0,np.pi,50); Xg,Ag=np.meshgrid(np.arange(120),a_,indexing='ij'); g_=grid(120,50); mi=F_('ti',(.80,.30,.24),bump=.3,nscale=4); mo=F_('to',(.66,.34,.28),bump=.4,nscale=4)
VI=obj(np.zeros((6000,3)),g_,mi); VO=obj(np.zeros((6000,3)),g_[:,::-1],mo); RM=[obj(np.zeros((240,3)),grid(120,2) if k else grid(120,2)[:,::-1],mo) for k in (0,1)]; EN=obj(np.zeros((100,3)),grid(2,50),mo)
jag=.10*np.sin(a_*7)+.07*np.sin(a_*13+1); L_=15.; me=rbcd(.36); C=[(inst(me),r.uniform(0,2*np.pi),r.uniform()**.5*.9,(i+r.uniform(0,.6))/150*L_,r.uniform(0,6,3),r.normal(0,1,2)) for i in range(150)]
pd=data(ico(3)[0]*A_([1,1,.38]),ico(3)[1],F_('plt',(.90,.80,.66),bump=.3)); v,f_=ico(3); pk=nz(v,5,8); sp=data(v*(.82+.85*np.clip(pk-.75,0,None))[:,None],f_,F_('plt2',(.94,.80,.58),bump=.35)); PL=[]
for i in range(300):
    for _ in range(40):
        x=r.uniform(.35,2.5); rr=1.28*math.sqrt(max(0,1-((x-1.35)/1.25)**2)); th=r.uniform(0,2*np.pi); q=r.uniform()**.5; p=A_([x,rr*q*math.sin(th)*.75,rr*q*math.cos(th)])
        if all(np.linalg.norm(p-u[2])>.19 for u in PL): break
    PL.append((inst(pd,s=.15),inst(sp,s=.15),p,q,r.uniform(0,6,3),r.normal(0,1,2)))
PL.sort(key=lambda u:-np.hypot(u[2][1],u[2][2])-.8*u[2][0]+.0); FB=[]; fm=F_('fibn',(.95,.84,.62),coat=.15)
for i in range(150):
    w=np.linspace(0,1,16)[:,None]; q0,q1=[(lambda x,h:A_([1.35+1.55*x,-1.20*math.sqrt(max(.05,1-min(1,(x*x+h*h))))-.12,1.5*h]))(*(lambda a,q:(q*math.cos(a),q*math.sin(a)))(r.uniform(0,2*np.pi),r.uniform(.45,1.08))) for _ in (0,1)]; FB.append((q0,q1,A_([r.normal(0,.2),-r.uniform(.25,.5),r.normal(0,.2)]),r.uniform(.018,.034),r.uniform(),[None]))
TR=[(inst(me),A_([1.35+1.35*math.cos(q)*w,-1.28*math.sqrt(1-.8*w*w)-.08,1.3*math.sin(q)*w]),r.uniform(0,6,3),r.uniform()) for q,w in zip(r.uniform(0,6.28,16),r.uniform(.3,1,16))]
def Rv(x,f): k=ss(f,6,60); return 1.12-.34*k*sm((x+3.4)/3.6)+.04*np.sin(x*1.3)
def trav(f): t=np.arange(0,max(f,0)+1e-6,1.); return float(sum(.17*(1-.35*ss(q,6,60))*(1-ss(q,55,104)) for q in t))
def frame(f):
    R=Rv(xs,f); 
    def cyl(rad): X=xs[:,None]+jag[None]*sm((xs[:,None]+1)/2); return np.stack([X,rad[:,None]*np.sin(a_)[None],rad[:,None]*np.cos(a_)[None]],-1).reshape(-1,3)
    A,B=cyl(R),cyl(R+.22); setv(VI,A); setv(VO,B)
    for j,o in zip((0,49),RM): setv(o,np.stack([A.reshape(120,50,3)[:,j],B.reshape(120,50,3)[:,j]],1).reshape(-1,3))
    setv(EN,np.concatenate([A.reshape(120,50,3)[-1],B.reshape(120,50,3)[-1]])); T=trav(f)
    for o,a,q,s,rt,w in C:
        x=(s+T)%L_-8.; R_=float(Rv(min(x,XE),f)); k=max(0,x-XE); rad=max(.05,R_-.32)*q; p=A_([x*1.,.10+abs(rad*math.sin(a)),rad*math.cos(a)]); p=p+A_([0,-.10*k+.12*w[0]*k,.16*w[1]*k-.045*k*k]); put(o,p,rt+x*.5,hide=False)
    for i,(d,s,p,q,rt,w) in enumerate(PL):
        t0=8+i/300*112; u=(f-t0)/26.+1; src=A_([p[0]-9.*(1-min(u,1)),.05+.35*abs(w[0])*(1-min(u,1)),p[2]*.55*(1-min(u,1))+p[2]*min(u,1)]); lim=float(Rv(min(src[0],XE),f))-.16; 
        if src[0]<XE-.1: src[2]=np.clip(src[2],-lim,lim)
        src[1]=src[1]+(p[1]-src[1])*sm(u); b=ss(f,t0,t0+10); put(d,src,rt+f*.05*(1-min(max(u,0),1)),s=.15*(1-b)+1e-3,hide=u<0 or b>=1); put(s,p,rt,s=.10+.115*b if b>0 else 1e-3,hide=b<=0)
    for o,p,rt,u in TR: k=ss(f,92+22*u,122+22*u); put(o,p+A_([3.4,-.5,-.6])*(1-k),rt+k*2,hide=f<92+22*u)
    for q0,q1,w,rr,u,h in FB:
        if h[0]: bpy.data.objects.remove(h[0]); h[0]=None
        k=ss(f,96+34*u,126+34*u)
        if k>.04: t=np.linspace(0,k,16)[:,None]; h[0]=tube(q0*(1-t)+q1*t+np.sin(np.pi*t)*w,rr,fm,5)
