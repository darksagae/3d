# aortic valve seen from the aorta. MODE as: 0-39 healthy beat, 30-180 calcium grows in the pockets and the opening gets small, 200-239 loop; ar: 0-39 healthy, 30-120 the pockets shrink and do not meet, blood falls back, 160-199 loop
import valves as VL
MD=os.environ.get('MODE','as'); r=R3(6); R=1.95; NU,NV=70,34; g=grid(NU,NV); nn=NU*NV; ed=np.arange(NU)*NV+NV-1; rim=np.column_stack([ed[:-1],ed[1:],ed[1:]+nn,ed[:-1]+nn]); LV_=vmat('leaf',rough=.34,bump=.16,ns=4,coat=.45,mott=.07); us=np.repeat(np.linspace(0,1,NU),NV); vs=np.tile(np.linspace(0,1,NV),NU); uv=np.column_stack([us*7,vs*4])
def cusps(op,gap,lim): return [np.asarray(V,float) for V,F in VL.aortic_cusps(R=R,H=1.35,open_=op,gap=gap,nu=NU,nv=NV,limit=lim,rot=90.)]
def shell(V,t):
    P=V.reshape(NU,NV,3); n=np.cross(np.gradient(P,axis=0),np.gradient(P,axis=1)); n/=np.linalg.norm(n,axis=-1)[...,None]+1e-9; n=np.where(n[...,2:]<0,-n,n); t=t.reshape(NU,NV,1); return np.vstack([(P+n*t).reshape(-1,3),(P-n*t).reshape(-1,3)]),n.reshape(-1,3)
CS=[cmesh(f'cu{k}',np.zeros((2*nn,3)),np.vstack([g,(g+nn)[:,::-1],rim]),np.ones((2*nn,3)),LV_) for k in range(3)]
# root of the aorta with its three pockets in the wall and two coronary openings
wl=vmat('aow',rough=.36,bump=.16,ns=2.6,coat=.45,mott=.10); q=np.linspace(0,2*np.pi,240); z=np.linspace(-1.5,1.75,110); Q,Z=np.meshgrid(q,z,indexing='ij'); sn=np.abs(np.sin(1.5*(Q-np.radians(30)))); RR=R*(1.0+.27*sn**1.1*np.exp(-((Z-.35)/1.15)**2)+.05*sm((Z-1.4)/3.)); P=np.stack([RR*np.cos(Q),RR*np.sin(Q),Z],-1).reshape(-1,3); c=np.tile(A_([.62,.22,.16]),(len(P),1))*(1+.07*nz(P,1.,3)+.05*nz(P,3,5))[:,None]
for a in (np.radians(90),np.radians(210)): p=A_([R*1.22*math.cos(a),R*1.22*math.sin(a),1.05]); d=np.linalg.norm(P-p,axis=1); c=paint(c,1-sm((d-.20)/.07),(.10,.008,.008)); c=paint(c,np.exp(-((d-.30)/.07)**2)*.6,(.80,.50,.38))
cmesh('root',P,grid(240,110),c,wl); PO=P.copy(); PO[:,:2]*=1.17; cmesh('rooto',PO,grid(240,110)[:,::-1],c*A_([1.05,1.15,1.1]),wl); i_=np.arange(240)*110+109; rm=np.vstack([P[i_],P[i_]*[1.085,1.085,1]+[0,0,.05],PO[i_]]); rc=np.tile(A_([.70,.34,.24]),(720,1)); cmesh('rootr',rm,grid(3,240),rc,wl)
dp=F_('deep',(.30,.04,.035),bump=.4,nscale=2,coat=.35); zz=np.linspace(0,1,24); obj(np.stack([np.outer(1+0*zz,np.cos(q))*R*1.0,np.outer(1+0*zz,np.sin(q))*R*1.0,np.repeat((-1.45-4.5*zz)[:,None],240,1)],-1).reshape(-1,3),grid(24,240),dp); obj(np.stack([np.outer(zz,np.cos(q))*R*1.05,np.outer(zz,np.sin(q))*R*1.05,np.full((24,240),-5.8)],-1).reshape(-1,3),grid(24,240),dp)
cal=F_('calc',(.93,.86,.68),rough=.6,bump=.9,nscale=9,mottled=.2,coat=.1); CA=[]
if MD=='as':
    for k in range(3):
        for j in range(15): u=r.uniform(.16,.84); v=float(np.clip(r.beta(1.6,1.5),.08,.86)); CA.append((inst(blob(cal,9,.10,r.integers(1,99),l=2)),k,int(u*(NU-1))*NV+int(v*(NV-1)),r.uniform(.55,1.5),r.uniform(0,6,3),r.uniform(0,.6)))
me=rbcd(.16); CE=[(inst(me),r.uniform(0,2*np.pi),math.sqrt(r.uniform()),r.uniform(),r.uniform(0,6,3)) for _ in range(210)]; BK=[(inst(me),r.uniform(0,2*np.pi),math.sqrt(r.uniform()),r.uniform(),r.uniform(0,6,3)) for _ in range(80 if MD=='ar' else 0)]
view=std((0,-3.5,10.2),(0,-.35,-.1),lens=50,fs=11); cyc.area('fr',(-2,-2,8),(0,0,0),2.4,150,(1,.94,.88))
for o_ in scn.objects:
    if o_.type=='LIGHT' and o_.name!='fr': o_.data.energy*=.62
cyc.area('in',(.3,-.6,6.),(0,0,-2),1.6,170,(1,.9,.85))
def opn(p): return float(sm((p-.12)/.10)*(1-sm((p-.44)/.10)))
def frame(f):
    p=(f%40)/40.; op=opn(p); k=ss(f,30,180) if MD=='as' else ss(f,30,120); lim=1-.70*k if MD=='as' else 1.; gap=.58*k if MD=='ar' else 0.; V3=cusps(op,gap,lim); wob=0.
    if MD=='as': V3=[V*(1-0)+0 for V in V3]
    TN=[]
    for i,(o,V) in enumerate(zip(CS,V3)):
        t=.020+(.060*k*(.4+.6*np.clip(nz(uv,1.2,i),0,1)) if MD=='as' else .030*k*np.exp(-((vs-.95)/.12)**2)); S_,n=shell(V,np.clip(t,.015,.16)); setv(o,S_); TN.append((V,n)); c=np.tile(A_([.80,.60,.46]),(nn,1))*(1+.05*nz(uv,1.5,i+3))[:,None]
        c=paint(c,k*np.clip(.45+.8*nz(uv,1.1,i+9),0,1)*(.8 if MD=='as' else .35),(.92,.82,.62) if MD=='as' else (.90,.74,.62)); setc(o,np.vstack([c,c]))
    for o,i,j,s,rt,t0 in CA: V,n=TN[i]; a=ss(k,t0,t0+.4); put(o,V[j]+n[j]*(.05+.07*s*a),rt,s=1.55*s*a+1e-3,hide=a<.02)
    area=(.80 if MD=='ar' else 1-.72*k); th3=lambda a:1-.18*np.cos(3*(a-np.pi/2))
    mv_=(f//40)*1.+float(sm((p-.14)/.42)); 
    for o,a,q_,u,rt in CE:          # upstream: thrown out in systole, drifts on after it
        t=(u+mv_/3.)%1.; z=-5.2+11.*t; nr=math.exp(-((z-.1)/.9)**2); w=R*.80*q_; wn=R*.62*(area if MD=='as' else 1.)*q_*th3(a); x=w*(1-nr)+wn*nr; vis=(z<-1.5 or z>.9 or op>.45); put(o,(x*math.cos(a),x*math.sin(a),z),rt+t*8,s=max(1e-3,min(1.,9*t,9*(1-t)))*(1. if vis else 1e-3),hide=not vis or z>5.2)
    di=float(sm((p-.52)/.08)*(1-sm((p-.98)/.02)*1.)) if p>.5 else float(1-sm(p/.10)); dm=(f//40)*1.+float(sm((p-.52)/.46))
    for o,a,q_,u,rt in BK:          # falls back through the hole while the ventricle rests
        t=(u+dm/2.)%1.; z=2.4-6.4*t; nr=math.exp(-((z+.1)/1.0)**2); x=R*.62*q_*(1-nr)+gap*.62*q_*nr; e=k*di; put(o,(x*math.cos(a),x*math.sin(a),z),rt+t*8,s=max(1e-3,min(1.,8*t,8*(1-t))*e),hide=e<.03)
