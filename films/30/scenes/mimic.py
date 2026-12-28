# above: a chain of streptococci with hairs that carry a red mark. below: a heart valve that carries a similar mark. Antibodies made for the germ also land on the valve, and small warts grow on its edge. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(6); cm=F_('str',(.40,.34,.66),bump=.3,nscale=7,coat=.35); S0=A_([0,0,2.9]); mark=glow('mk',(.98,.24,.18),.4)
hair=beads([[0,0,.0],[.012,0,.09],[-.012,0,.18],[.01,0,.27]],.034,F_('mpr',(.40,.72,.72),coat=.3),l=1); tipm=ball(mark,2); PN=[]; BE=[]; sph=[A_([math.sqrt(1-z*z)*math.cos(i*2.39996),math.sqrt(1-z*z)*math.sin(i*2.39996),z]) for i in range(90) for z in (1-2*(i+.5)/90,)]
cb=ball(cm,4,(.52,)*3,b=.03); CP=[A_([(i-3)*.93,.12*math.sin(i*2),.42*math.sin(i*1.15+.4)]) for i in range(7)]; G=empty(tuple(S0)); 
for i,p in enumerate(CP):
    inst(cb,p,par=G)
    for n in sph:
        q=p+n*.50
        if any(np.linalg.norm(q-CP[j])<.60 for j in range(7) if j!=i): continue
        o=inst(hair,q,par=G); o.rotation_euler=Vector(n).to_track_quat('Z','Y').to_euler(); inst(tipm,p+n*.83,s=.050,par=G); PN.append((p+n*.83,n))
# valve: two leaflets, cut lengthwise, hanging from their ring and meeting in the middle
NU2,NW,NY=110,16,30; u=np.linspace(0,1,NU2); w=np.linspace(-1,1,NW); yy=np.linspace(-1.1,2.6,NY); wr=[]
def line(side,op): x=side*(4.3-(4.3-.03-1.22*op)*u); z=-1.15-1.75*u**1.5-.95*op*u**2+.20*np.sin(u*3.1); return x,z
def leaf(side,op,k):
    x,z=line(side,op); th=.17*(1-.45*u)+.20*np.exp(-((u-.0)/.16)**2)+(.05+.10*k)*np.exp(-((u-.93)/.09)**2); th=th*np.sqrt(np.clip(1-((u-.955)/.0455).clip(0,1)**2,.003,1)); dx,dz=np.gradient(x),np.gradient(z); L=np.hypot(dx,dz); nx,nz_=-dz/L*(-side)*-1,dx/L*(-side)*1.; nx,nz_=(nx,nz_) if nz_[10]>0 else (-nx,-nz_); return x,z,nx,nz_,th
nU,nW=np.meshgrid(u,w,indexing='ij'); n=nz(np.column_stack([nU.ravel()*6,nW.ravel()]),3,3); c=np.tile(A_([.96,.84,.74]),(NU2*NW,1)); W_=nW.ravel(); c=paint(c,np.abs(W_)<.35+.1*n,(.99,.93,.86)); c=paint(c,(np.sin(W_*14+n*2)>.55)*(np.abs(W_)<.8)*.45,(.86,.62,.54)); c=paint(c,np.abs(W_)>.86,(.88,.56,.48)); c=paint(c,(nU.ravel()<.12)*.6,(.78,.34,.28))
FCm=vmat('vlv',rough=.5,bump=.22,ns=5,coat=.15); sm_=F_('vls',(.94,.72,.64),bump=.25,nscale=3,coat=.45); LF=[]
for s in (-1,1): LF.append((s,cmesh(f'lf{s}',np.zeros((NU2*NW,3)),grid(NU2,NW),np.clip(c,0,1),FCm),obj(np.zeros((NU2*NY,3)),grid(NU2,NY),sm_),obj(np.zeros((NU2*NY,3)),grid(NU2,NY),sm_)))
wall=F_('hwl',(.66,.20,.17),bump=.4,nscale=4,coat=.25); [inst(ball(wall,4,(1.0,2.6,2.3),b=.05),(s*5.0,1.2,-1.6)) for s in (-1,1)]
MK=[(s,q,y,inst(hair),inst(tipm)) for s in (-1,1) for q in np.linspace(.10,.93,13) for y in (-.95,-.2)]
wt=ball(F_('wart',(.86,.40,.30),bump=.5,nscale=6,coat=.4),3,b=.12,seed=3); WT=[(inst(wt),s,.80+.17*r.uniform(),r.uniform(-1.15,.6),r.uniform(.11,.20),r.uniform()) for s in (-1,1) for _ in range(11)]
Y=beads(A_([[0,0,.42],[0,0,.32],[0,0,.22],[.09,0,.14],[.15,0,.03],[-.09,0,.14],[-.15,0,.03]]),A_([.062,.055,.062,.055,.064,.055,.064]),F_('igg',(.92,.74,.20),coat=.3),l=2)
fr=[(p,n) for p,n in PN if n[1]<.15 and abs(p[0])<3.4]; r.shuffle(fr); AB=[(inst(Y),*fr[i],10+50*r.uniform(),r.normal(0,1,3)) for i in range(24)]; VB=[]
for j,(s,q,y,h,t) in enumerate(MK):
    if y<-.5 and j%4!=3: VB.append((inst(Y),s,q,y,78+44*r.uniform(),r.normal(0,1,3)))
cy_=tubed([[0,0,0],[0,0,.5],[0,0,1]],1.,F_('chd',(.97,.92,.84),coat=.4),8); CH=[(inst(cy_),s,q,y,b) for s in (-1,1) for q,b in ((.93,.0),(.80,.25),(.66,.5)) for y in (-1.0,-.2,.7)]; pm=F_('pap',(.70,.22,.19),bump=.4,nscale=5,coat=.3); [inst(tubedr([[s*2.0,-.2,-7],[s*1.9,-.2,-6.2],[s*1.75,-.2,-5.4],[s*1.70,-.2,-5.1]],[.75,.62,.40,.10],pm,20)) for s in (-1,1)]
rb=Drift(9,(-9,9),(3.2,7),(-6,4.8),.8,.05,4); view=std((.4,-13.0,1.4),(0,0,.0))
def frame(f):
    a=2*np.pi*f/120; rb.go(f); put(G,S0+A_([.06*math.sin(a),0,.06*math.cos(a)]),(.0,.04*math.sin(a),0)); k=ss(f,120,190); op=.55*max(0,math.sin(2*np.pi*f/100-.6))**1.5; P={}
    for s,o1,o2,o3 in LF:
        x,z,nx,nz2,th=leaf(s,op,k); P[s]=(x,z,nx,nz2,th); setv(o1,np.stack([x[:,None]+nx[:,None]*th[:,None]*w[None],np.full((NU2,NW),-1.1),z[:,None]+nz2[:,None]*th[:,None]*w[None]],-1).reshape(-1,3))
        for o,g in ((o2,1),(o3,-1)): setv(o,np.stack([(x+nx*th*g)[:,None]+s*(.55*u[:,None]**2*((yy[None]+1.1)/3.7)**2),np.repeat(yy[None],NU2,0),(z+nz2*th*g)[:,None]+.10*np.sin(yy[None]*2.2)*u[:,None]*(yy[None]>-1.1)],-1).reshape(-1,3))
    def on(s,q,off): x,z,nx,nz2,th=P[s]; i=[float(np.interp(q,u,v)) for v in (x,z,nx,nz2,th)]; return A_([i[0]+i[2]*(i[4]+off),0,i[1]+i[3]*(i[4]+off)]),math.atan2(i[2],i[3])
    for s,q,y,h,t in MK: p,an=on(s,q,0); put(h,p+A_([0,y,0]),(0,an,0),1.7); p,an=on(s,q,.52); put(t,p+A_([0,y,0]),s=.082)
    for o,s,q,y,b in CH: p,an=on(s,q,0); x,z,nx,nz2,th=P[s]; p=p-A_([float(np.interp(q,u,nx)),0,float(np.interp(q,u,nz2))])*2*float(np.interp(q,u,th))*.95+A_([0,y,0]); e_=A_([s*(1.62+.28*b),-.2+.15*y,-5.25-.1*b]); d=e_-p; put(o,p,s=(.028,.028,np.linalg.norm(d))); o.rotation_euler=Vector(d).to_track_quat('Z','Y').to_euler()
    for o,s,q,y,sz,u0 in WT: p,an=on(s,q,.02); g=ss(f,120+30*u0,160+30*u0); put(o,p+A_([0,y,0]),s=sz*g+1e-4,hide=g<=0)
    for o,p,nn,t0,v in AB: g=ss(f,t0,t0+30); m=rot(G.rotation_euler); put(o,A_(G.location)+m@(p+nn*.02)+(nn*2.6+v*.8)*(1-g),s=min(1,9*g)+1e-4,hide=g<=0); o.rotation_euler=Vector(nn+v*.5*(1-g)).to_track_quat('Z','Y').to_euler()
    for o,s,q,y,t0,v in VB: g=ss(f,t0,t0+40); p,an=on(s,q,.55); st=A_([s*(.6+1.2*abs(v[0])),-1.2,2.0+.5*v[2]]); put(o,st*(1-g)+(p+A_([0,y,0]))*g,(0,an+v[1]*2*(1-g),0),s=min(1,9*g)+1e-4,hide=g<=0)
