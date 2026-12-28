# a nerve cut across. MODE=enter: rods ride in a small vessel, stick to its lining and cross into the bundle (0-180).
# MODE=react: defence cells and fluid pour into a bundle that cannot stretch, fibres are crushed and signals stop (0-120); steroid: it calms (140-230)
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','enter'); r=R3(11)
FA=[(0,.40,1.56),(-1.72,-1.62,.78),(1.55,-1.78,.84),(-1.70,2.18,.62),(1.66,2.16,.64)]; VS=[(2.28,.62,.40),(-2.30,.60,.30)]; EX,EZ=3.15,3.75
# painted face
na=361; nr=150; Rr,Aa=np.meshgrid(np.linspace(0,1,nr),np.linspace(0,2*np.pi,na),indexing='ij'); wob=1+.035*np.sin(3*Aa+1)+.02*np.sin(5*Aa); FX=(Rr*np.cos(Aa)*EX*wob).ravel(); FZ=(Rr*np.sin(Aa)*EZ*wob).ravel(); P2=np.column_stack([FX,FZ])
FY=.05*nz(P2,2.2,3)-.03*np.sin(20*Rr.ravel()); hole=np.zeros(len(FX),bool)
for x,z,q in FA: d=np.hypot(FX-x,FZ-z); FY=np.where(d<q+.12,-.28+.02*nz(P2,5,4),FY)
for x,z,q in VS: hole|=np.hypot(FX-x,FZ-z)<q
def face(react=0.):
    c=np.tile(A_([.70,.45,.36]),(len(FX),1))*(1+.10*nz(P2,1.6,5)+.08*np.sin(FX*9+3*np.sin(FZ*2))*np.cos(FZ*7))[:,None]; c=c*(1-.16*np.clip(np.sin(Rr.ravel()*70+4*nz(P2,1.2,2)),0,1))[:,None]; fat=sm((nz(P2,1.5,9)-.75)/.25); c=paint(c,fat*.7,(.86,.66,.30)); c=paint(c,sm((Rr.ravel()-.93)/.04),(.80,.62,.52))
    for x,z,q in FA:
        d=np.hypot(FX-x,FZ-z); c=paint(c,d<q+.12,(.62,.34,.28)); c=paint(c,(d<q+.12)*(d>q-.04)*(np.sin(d*75)>0),(.80,.55,.44)); e=mix((.80,.62,.50),(.78,.26,.20),np.full(len(d),react if (x,z,q)==FA[0] else 0.)); c=paint(c,(d<q-.02),e)
    for x,z,q in VS: d=np.hypot(FX-x,FZ-z); c=paint(c,d<q+.12,(.72,.14,.11))
    return c
FM=vmat('nf',rough=.5,bump=.3,ns=9,coat=.15,mott=.12); G_=grid(nr,na); FC=cmesh('face',np.column_stack([FX,FY,FZ]),G_[~hole[G_].any(1)],face(),FM)
yy=np.linspace(0,9,40); Yg,Ag=np.meshgrid(yy,np.linspace(0,2*np.pi,na),indexing='ij'); wb=1+.035*np.sin(3*Ag+1)+.02*np.sin(5*Ag); q_=np.stack([Yg*.9,Ag*3],-1).reshape(-1,2); br_=1+.012*nz(q_,2,7).reshape(Yg.shape); obj(np.stack([EX*wb*br_*np.cos(Ag),Yg,EZ*wb*br_*np.sin(Ag)],-1).reshape(-1,3),grid(40,na),F_('epi',(.78,.55,.46),bump=.5,nscale=5,mottled=.25)); 
vsm=F_('evs',(.60,.06,.06),coat=.4); [(lambda A:tube(np.column_stack([EX*1.05*(1+.035*np.sin(3*A+1)+.02*np.sin(5*A))*np.cos(A),yy+.02,EZ*1.05*(1+.035*np.sin(3*A+1)+.02*np.sin(5*A))*np.sin(A)]),.060,vsm,8))(a0+.07*np.sin(yy*1.1+k)) for k,a0 in enumerate((.25,.9,1.35,-.5))]
for x,z,q in VS:   # vessels: tube running back
    t,a=np.meshgrid(np.linspace(-.12,7,20),np.linspace(0,2*np.pi,49),indexing='ij'); [obj(np.stack([x+R*np.cos(a),t,z+R*np.sin(a)],-1).reshape(-1,3),grid(20,49)[:,::s_],m) for R,m,s_ in ((q,F_('vin',(.80,.26,.20),coat=.3),1),(q+.09,F_('vou',(.66,.20,.16)),1))]; obj(np.stack([np.stack([x+R*np.cos(a[0]),0*a[0]-.12,z+R*np.sin(a[0])],-1) for R in (q,q+.09)]).reshape(-1,3),grid(2,49),F_('vin'))
RB=[(inst(rbcd(.15)),k,u,a,w,rt) for k,n in ((0,44),(1,20)) for u,a,w,rt in zip(r.uniform(0,1,n),r.uniform(0,6.28,n),r.uniform(0,1,n)**.5,r.uniform(0,6,(n,3)))]
# fibres
def ringmesh(inner=.60):
    a=np.linspace(0,2*np.pi,25); prof=[(inner,.30),(inner,-.02),(.70,-.085),(.86,-.085),(1.,-.02),(1.0,.30)]; return data(np.stack([np.column_stack([R*np.cos(a),0*a+y,R*np.sin(a)]) for R,y in prof]).reshape(-1,3),grid(len(prof),25),F_('mye',(.90,.80,.58),rough=.38,bump=.12,nscale=8,mottled=.10,coat=.35))
MY=ringmesh(); co=ball(F_('axc',(.52,.60,.78),bump=.15,coat=.25),3,(.60,.30,.60)); gl=ball(glow('sig',(1.,.86,.42),2.2),2,(.36,.20,.36)); sm_=ball(F_('rem',(.58,.62,.76)),2,(1,.5,1)); FB=[]
for k,(x,z,q) in enumerate(FA):
    pts=[]; 
    for _ in range(9000):
        R=r.choice([.17,.14,.115,.10]) if k==0 else r.choice([.13,.11,.09]); a,w=r.uniform(0,6.283),r.uniform()**.5*(q-.10-R); p=(w*math.cos(a),w*math.sin(a))
        if all(math.hypot(p[0]-u[0],p[1]-u[1])>(R+u[2])*1.04 for u in pts): pts.append((*p,R))
        if len(pts)>(150 if k==0 else 44): break
    for p0,p1,R in pts: FB.append((inst(MY),inst(co),inst(gl),k,p0,p1,R,r.uniform(),r.uniform(0,1)))
rods=lep(.17,.036,.02); RD=[(inst(rods),r.uniform(0,6,3),r.normal(0,1,3),k) for k in range(16)]
LY=[]
if MD=='react':
    for k in range(34): c=(lymphocyte(.17,k%4+2,l=3) if k%3 else macrophage(.21,k%3+3,l=3)); a=r.uniform(0,6.28); w=r.uniform()**.5*1.30; LY.append((c,(w*math.cos(a),w*math.sin(a)),r.uniform(),k))
view=std((3.2,-13.0,3.2),(.12,0,-.55),fs=6.,lens=44)
def frame(f):
    if MD=='react': u=ss(f,16,112)*(1-ss(f,146,226)); setc(FC,face(.75*u)); FC.data.update()
    else: u=0.
    for o,k,q,a,w,rt in RB: x,z,R=VS[k]; y=2.3-((q+f/60.)%1)*2.3+.04; put(o,(x+(R-.15)*w*math.cos(a),y,z+(R-.15)*w*math.sin(a)),rt+f*.04)
    for m,c,g,k,p0,p1,R,ph,cr in FB:
        x,z,q=FA[k]; s=1.; dx=dz=0.; lost=0.
        if k==0 and u>0: s=1-(.18+.34*cr)*u; h=math.hypot(p0,p1); e=.10*u*(h/q)**2; dx,dz=p0*e*.6,p1*e*.6; lost=sm((u-(.25+.6*ph))/.12)
        y=-.30; put(m,(x+p0+dx,y,z+p1+dz),(0,ph*6,0),(R*s*(1+.18*u*cr*(k==0)),R,R*s)); put(c,(x+p0+dx,y-.012,z+p1+dz),(0,ph*6,0),(R*s,R,R*s)); b=((f/30.+ph*3)%1); on=math.exp(-((b-.5)/.13)**2)*(1-lost); put(g,(x+p0+dx,y-R*.22,z+p1+dz),s=max(R*s*on*1.35,1e-4),hide=on<.06)
    for o,rt,v,k in RD:
        x,z,q=VS[0]
        if MD!='enter': o.hide_render=True; continue
        t0=4*k; a=2.2+1.9*(k/15.); T=FA[0]; e=A_([x+(q-.04)*math.cos(a),-.20,z+(q-.04)*math.sin(a)]); s0=A_([x+.12*v[0]*.5,2.6,z+.12*v[2]*.5]); tg=A_([T[0]+(.35+.9*((k*.37)%1))*math.cos((k*2.4)),-.50,T[1]+(.35+.9*((k*.61)%1))*math.sin(k*2.4)])
        u1=ss(f,t0-10,t0+34); u2=ss(f,70+3*k,142+2.4*k); p=(s0*(1-u1)+e*u1)*(1-u2)+tg*u2+A_([0,-.42*math.sin(math.pi*u2),0]); put(o,p,rt*(1-u1)+A_([.2*v[0],v[1],.4*v[2]])*u1+A_([0,1.5*u2,0]),hide=u1<=0.)
    for c,p,ph,k in LY:
        x,z,q=VS[0] if k%4 else VS[1]; t0=8+78*ph; a=ss(f,t0,t0+34); b=ss(f,146+50*ph,186+40*ph); w=a*(1-b); T=FA[0]; src=A_([x,-.35,z]); dst=A_([T[0]+p[0],-.62,T[1]+p[1]]); pos=src*(1-w)+dst*w+A_([0,-.35*math.sin(math.pi*w),0]); c.at(pos,(0,k,0),max(1e-3,min(1.,w*5))); hide(c.e,w<=.01)
