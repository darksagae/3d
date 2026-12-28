# one leprosy rod, opened: it divides in two (14-104). Drugs: rifampicin stops the gene reader (124-150), dapsone blocks the folate enzyme (144-170), clofazimine enters the waxy coat (162-190); both rods break down (188-232)
exec(open(HERE+'/lib.py').read()); r=R3(5); L=3.2; na,n=60,46; a=np.linspace(-np.pi/2+.95,1.5*np.pi-.95,na); uu=np.linspace(0,1,n)
LAY=[(.86,1.0,F_('wax',(.90,.66,.26),rough=.30,bump=.4,nscale=5,mottled=.25,coat=.5)),(.79,.855,F_('wal',(.52,.10,.24),rough=.4,bump=.3,nscale=9,mottled=.2)),(.735,.785,F_('mem',(.86,.50,.40),rough=.4,bump=.2,nscale=14,mottled=.15))]
def verts(ri,ro,d,ln,dead=0,sg=1):
    def prof(R):
        th=1-R; z=uu*ln; e=np.clip((ln-th-z)/.95,0,1); cap=np.sqrt(np.clip(1-(1-e)**2,0,1)); e2=np.clip((z-th)/.95,0,1); cp2=np.sqrt(np.clip(1-(1-e2)**2,0,1)); pin=1-.16*np.exp(-(z/.35)**2)*min(1,d*3); return R*cap*(pin*(1-d)+cp2*d)+.002
    R=np.r_[prof(ri),prof(ro)[::-1]]; Z=np.r_[uu,uu[::-1]]*ln; A,I=np.meshgrid(a,np.arange(2*n),indexing='ij'); V=np.stack([R[I]*np.cos(A),R[I]*np.sin(A),sg*Z[I]],-1).reshape(-1,3)
    if dead>0: q=nz(V,1.7,3); V=V*(1-.10*dead+.26*dead*np.clip(q,-1,1))[:,None]+A_([0,0,1])*(.10*dead*nz(V,4,8))[:,None]
    return V
F0=grid(na,2*n); caps=[[j*2*n+i,j*2*n+i+1,j*2*n+2*n-2-i,j*2*n+2*n-1-i][::fl] for j,fl in ((0,1),(na-1,-1)) for i in range(n-1)]; F0=np.vstack([F0,A_(caps)])
def dnac(seed,s):
    q=R3(seed); t=np.linspace(0,2*np.pi,260); P=sum(q.normal(0,1,(3,))[None]*np.cos(k*t+q.uniform(0,6))[:,None]/k**.55+q.normal(0,1,(3,))[None]*np.sin(k*t)[:,None]/k**.55 for k in range(1,9)); P=P/np.abs(P).max(0); return P*A_(s)
dn=F_('dna',(.30,.40,.78),rough=.3,coat=.4); pm=F_('pol',(.28,.60,.42),coat=.3); en=F_('fol',(.55,.42,.80),coat=.3); rb=ball(F_('rib',(.80,.62,.50)),2,b=.15); fo=ball(F_('fo',(.96,.82,.30),coat=.4),2)
rnm=F_('rna',(.95,.62,.22)); PB=blob(pm,9,.22,3,.55); EB=blob(en,8,.24,8,.55)
class Half: pass
HV=[]
for sg in (1,-1):
    h=Half(); h.e=empty(); h.sg=sg; h.S=[obj(verts(ri,ro,0,L,sg=sg),F0 if sg>0 else F0[:,::-1],m) for ri,ro,m in LAY]
    for o in h.S: o.parent=h.e
    C=dnac(3 if sg>0 else 4,(.46,.34,1.45)); h.C=C; h.d=empty(); h.d.parent=h.e; inst(tubed(np.vstack([C,C[:2]]),.046,dn,8),par=h.d); h.P=[]
    for i in (np.argsort(C[:,1])[[2,28]].tolist()+[int(np.argmin(C[:,1]+.5*np.abs(C[:,2]-.7)))]):
        p=inst(PB,C[i]+A_([0,-.06,0]),r.uniform(0,6,3),.52,par=h.d); t=np.linspace(0,1,30); w=r.uniform(0,6); s=inst(tubedr(np.column_stack([.62*t+.05*np.sin(9*t+w),-.10*t,.10*np.sin(7*t+w)]),.026,rnm,6),C[i]+A_([.1,-.2,0]),(0,r.uniform(-1,1),0),par=h.d); h.P.append((p,s,r.uniform(),C[i]))
    h.E=[(inst(EB,q,r.uniform(0,6,3),.62,par=h.e),q) for q in (A_([.46,-.22,sg*.85]),A_([-.45,-.22,sg*2.15]))]; h.F=[(inst(fo,par=h.e),k%2,r.uniform(),r.normal(0,1,3)) for k in range(14)]
    h.R=[(inst(rb,par=h.e),A_([.66*math.sqrt(r.uniform())*math.cos(q),-.05+.5*r.uniform(-.5,.9),sg*z]),r.normal(0,1,3),r.uniform(.045,.075),r.uniform()) for q,z in zip(r.uniform(0,6.28,150),r.uniform(.12,L-.45,150))]; HV.append(h)
rf=ball(glow('rif',(.95,.22,.04),.55),2,(.095,.07,.08),b=.12); dp=ball(glow('dap',(.90,.95,1.),.5),2,(.085,.06,.07),b=.12); cl=ball(glow('clo',(.50,.02,.10),.45),2,(.085,.06,.07),b=.12); DG=[]
for h in HV:
    for (p,s,ph,c) in h.P: DG+=[(inst(rf,par=h.e),'d',h,c+A_([.05*q,-.33,.10*(q-1)]),124+8*r.uniform(),r.normal(0,1,3)) for q in range(3)]
    for (o,q) in h.E: DG+=[(inst(dp,par=h.e),'e',h,q+A_([.10*(k-1),-.26,.06*k]),144+8*r.uniform(),r.normal(0,1,3)) for k in range(3)]
    for k in range(46): w=r.uniform(-np.pi/2+1.0,1.5*np.pi-1.0) if k%3 else r.choice([-np.pi/2+.98,1.5*np.pi-.98]); w=w if math.sin(w)<.5 else -w; DG.append((inst(cl,par=h.e),'c',h,A_([.99*math.cos(w),.99*math.sin(w),h.sg*r.uniform(.45,2.6)]),162+12*r.uniform(),r.normal(0,1,3)))
BGR=lep(.62,.13,.04); BB=[]
for k in range(15): p=A_([r.uniform(-8,8),r.uniform(7,13),r.uniform(-9,8)]); BB.append((inst(BGR,p,r.uniform(0,6,3),r.uniform(1.4,2.2)),p,r.uniform(0,6,3)))
view=std((3.6,-15.2,2.0),(0,0,-.55),fs=2.2,lens=44); T0=Matrix.Rotation(math.radians(24),4,'Y')
def frame(f):
    d=ss(f,40,92); gr=ss(f,8,60); sp=ss(f,86,118); br=ss(f,188,232); view((3.6+.5*math.sin(f/240*6.283),-15.4,2.0))
    for h in HV:
        ln=2.55+.65*gr; h.e.matrix_world=T0@Matrix.Translation((h.sg*.62*sp,0,h.sg*(-.012+.13*sp)))@Matrix.Rotation(h.sg*.16*sp,4,'Y'); 
        for o,(ri,ro,m) in zip(h.S,LAY): setv(o,verts(ri,ro,d,ln,br*(1.25 if ro>.9 else 1.),h.sg))
        g=1. if h.sg>0 else ss(f,10,46); z=h.sg*(.2+1.4*ss(f,14,70)); put(h.d,(0,-.02,z),(0,.1*math.sin(f*.03),0),(max(g,.02)*(1-.25*br),)*2+(max(g,.02)*(1-.45*br),))
        for o,q in h.E: o.location=tuple(q*A_([1,1,ln/L]))
        for p,s,ph,c in h.P: on=1-ss(f,146,156); q=((f/40.+ph)%1); s.scale=(max(q*on,1e-3),max(on*.9+.1,1e-3),max(on,1e-3)); s.hide_render=q*on<.03
        for o,k,ph,v in h.F: on=f<168; q=((f/50.+ph)%1); c=h.E[k][1]; put(o,c+A_([.0,-.22,0])+v*.38*q*A_([1,.4,1]),s=.052*math.sin(math.pi*q)**.5+1e-4,hide=not on)
        for o,p,v,s,ph in h.R:
            b=float(np.clip((f-196-22*ph)/26.,0,1)); q=p*A_([1,1,ln/L]) ; q=q+v*.02*math.sin(f*.12+ph*6); q=q+(A_([v[0]*1.1,-1.3-abs(v[1]),v[2]*1.0]))*b*(ph<.55); put(o,q,s=s*(1-.9*b*(ph<.55)),hide=b>.97 and ph<.55)
    for o,k,h,p,t0,v in DG:
        u=ss(f,t0,t0+26); e=p.copy()
        if k=='d': e=p+A_([0,0,h.d.location[2]])
        s=e+A_([2.2*np.sign(v[0])+2.6*v[0],-3.5-abs(v[1]),3.0*v[2]+h.sg*2]); put(o,s*(1-u)+e*u,v*3+f*.06*(1-u),hide=f<t0+1); 
    for o,p,q in BB: put(o,p+A_([.2*math.sin(f*.02+q[0]),0,.2*math.cos(f*.02+q[1])]),q+.1*math.sin(f*.02))
