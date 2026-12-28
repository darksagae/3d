# muscle fibres cut across: normal, then thin (no work), then thick (hard work). Same number all the time. 0..240
r=R3(5); view=std((3.7,-14.8,4.8),(.1,.6,-.05),fs=2.6); m=vmat('fib',rough=.42,bump=.3,ns=7,coat=.3); mo=F_('fs',(.60,.16,.14),bump=.5,nscale=4,coat=.35); nk=ball(F_('nu',(.30,.10,.34),bump=.3),3,(.30,.60,.12)); em=F_('emy',(.90,.74,.66),rough=.5,coat=.15); vs=F_('cp',(.70,.10,.09),coat=.4)
Q=[(0,0)]+[(math.cos(k*math.pi/3+.26),math.sin(k*math.pi/3+.26)) for k in range(6)]+[(math.sqrt(3)*math.cos(k*math.pi/3+.26+math.pi/6),math.sqrt(3)*math.sin(k*math.pi/3+.26+math.pi/6)) for k in range(6)]
nr,na=70,150; rad=np.linspace(0,1,nr)**.8; an=np.linspace(0,2*np.pi,na); Rg,Ag=np.meshgrid(rad,an,indexing='ij'); FB=[]
for i,(x,z) in enumerate(Q):
    sh=1-.045*np.cos(6*(an-.26-math.pi/6))+.02*np.sin(3*an+i); X,Z=Rg*np.cos(Ag)*sh[None],Rg*np.sin(Ag)*sh[None]; P=np.column_stack([X.ravel(),Z.ravel()]); hx=.082; G=A_([(a*hx+(b%2)*hx/2+r.normal(0,.006),b*hx*.87+r.normal(0,.006)) for a in range(-15,16) for b in range(-17,18)]); d,_=cKDTree(G).query(P,k=2); ed=d[:,1]-d[:,0]; dot=1-sm((d[:,0]-.027)/.008); c=np.tile(A_([.74,.24,.20]),(len(P),1))*(1+.06*nz(P,4,i)[:,None]); c=paint(c,(1-sm((ed-.004)/.014))*.8,(.92,.58,.48)); c=paint(c,dot*.55,(.44,.07,.08)); c=paint(c,sm((Rg.ravel()-.955)/.02),(.90,.62,.54)); y=-.03*np.sqrt(np.clip(ed/.05,0,1))+.02*nz(P,3,i+4)
    o=cmesh('f%d'%i,np.column_stack([P[:,0],y,P[:,1]]),grid(nr,na),c,m); Y=np.linspace(0,8,30); sd=obj(np.concatenate([np.column_stack([np.cos(an)*sh,0*an+yy,np.sin(an)*sh]) for yy in Y]),grid(30,na),mo); rim=tube(np.column_stack([np.cos(an)*sh,0*an-.01,np.sin(an)*sh]),.030,em,8); nu=[inst(nk) for _ in range(3)]; FB.append((x,z,o,sd,rim,nu,i,r.uniform(0,6,3)))
CP=[]; 
for k in range(6): a=(k+.5)*math.pi/3+.26; CP.append((a,1/math.sqrt(3)*1.0,inst(tubed(np.column_stack([0*np.linspace(0,8,20),np.linspace(0,8,20),0*np.linspace(0,8,20)]),.10,vs,14)),inst(rbcd(.075))))
def frame(f):
    k=1-.36*ss(f,34,104)+.66*ss(f,132,226); tw=.012*math.sin(f*.35)*ss(f,130,150); D=2.06*(k*1.0 if k>1 else .36+.64*k)
    for x,z,o,sd,rim,nu,i,ph in FB:
        s=k*(1+.03*math.sin(ph[0])); p=(x*D*.98,0,z*D*.98); sx=s*(1+tw); 
        for q in (o,sd,rim): put(q,p,s=(sx,1,sx))
        for n_,w in enumerate(nu): b=ph[n_]; put(w,(p[0]+math.cos(b)*sx*.985,.5+1.3*n_*(n_>0),p[2]+math.sin(b)*sx*.985) if n_ else (p[0]+math.cos(b)*sx*.95,-.02,p[2]+math.sin(b)*sx*.95),(0,-b+math.pi/2,0),s=.62 if n_==0 else .9)
    for a,q,t,c in CP: R_=D*q*1.0; pos=(R_*math.cos(a),.02,R_*math.sin(a)); put(t,pos); put(c,(pos[0],-.10,pos[2]),(1.4,.3,a))
