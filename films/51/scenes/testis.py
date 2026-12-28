# one seminiferous tubule cut across: cells move from the rim to the centre and become sperm. loop 120
exec(open(HERE+'/lib.py').read()); r=R3(3); C0=A_([0,.70]); RO=2.72
def dish(m,s=1.): v,f=ico(3); V=v*A_([1,.55,1])*s; return data(V,f,m)
cy=[F_('sg',(.80,.52,.62),bump=.2,coat=.25),F_('sc',(.92,.66,.70),bump=.2,coat=.25),F_('st',(.96,.80,.74),bump=.15,coat=.3)]; nu=[F_('n0',(.26,.08,.28),bump=.3),F_('n1',(.44,.16,.44),bump=.5,nscale=9),F_('n2',(.34,.20,.52),bump=.2)]; SZ=[.185,.225,.135]; NS=[.62,.60,.58]; CM=[(ball(c,4,(s,s*.6,s),b=.04,seed=i),ball(n,3,(s*k,s*.45,s*k),b=.05,seed=i)) for i,(c,n,s,k) in enumerate(zip(cy,nu,SZ,NS))]
def bg(x,z,d): q=np.column_stack([x,z]); rr=np.hypot(x,z-C0[1]); m=nz(q,1.5,2); c=mix((.90,.72,.66),(.80,.52,.52),np.clip(.5+.5*m,0,1)); c=paint(c,(np.sin(x*5+z*3+2*m)>.9)*.4,(.97,.86,.80)); return c
section((-4.6,4.6),lambda x,y:0*x+8,-8,bg,y=.42,nx=300,nz_=420,back=1.2)
a=np.linspace(0,2*np.pi,241); u=np.linspace(0,1,40); A,U=np.meshgrid(a,u,indexing='ij'); A,U=A.ravel(),U.ravel(); q=np.column_stack([U*RO*np.cos(A),U*RO*np.sin(A)+C0[1]]); m=nz(q,4,4); c=mix((.97,.86,.82),(.90,.70,.70),np.clip((U-.30)/.5+.25*m,0,1)); c=paint(c,U<.36+.02*np.sin(A*9),(.50,.22,.28)); ser=np.abs(((A/(2*np.pi)*12+.10*np.sin(U*9))%1)-.5)<.17*(1.25-U*.5); c=paint(c,ser*(U>.38)*.75,(.72,.80,.72)); cmesh('tb',np.column_stack([q[:,0],.10+.9*np.clip(.36-U,0,1),q[:,1]]),grid(241,40),c,vmat('tbm',rough=.5,bump=.15,ns=5,coat=.2))
for R_,w,col in ((RO+.06,.075,(.92,.60,.56)),(RO+.21,.045,(.96,.80,.72))): tube(np.column_stack([R_*np.cos(a),0*a+.02,R_*np.sin(a)+C0[1]]),w,F_(f'bm{w}',col,bump=.35),10)
sn=ball(F_('sen',(.50,.62,.50),bump=.25),3,(.15,.09,.10)); so=ball(F_('nu',(.34,.12,.30)),2,(.04,)*3)
for k in range(12): t=(k+.5+.0)/12*2*np.pi; p=A_([2.10*math.cos(t),-.05,2.10*math.sin(t)+C0[1]]); inst(sn,p,(0,-t,0)); inst(so,p+[0,-.09,0])
def lcell(p,s=1): inst(ball(F_('ley',(.90,.62,.34),bump=.3,coat=.2),4,(.27*s,.18*s,.25*s),b=.07,seed=int(abs(p[0])*9)),p); inst(ball(F_('nu',(.34,.12,.30)),3,(.10*s,.08*s,.10*s)),A_(p)+[0,-.15*s,0])
for p in ((-2.75,.1,3.45),(-2.35,.1,3.75),(-2.9,.1,3.05),(2.75,.1,3.35),(2.4,.1,3.8),(-2.75,.1,-1.75),(-2.35,.1,-2.15),(2.8,.1,-1.7),(2.35,.1,-2.2),(2.95,.1,-1.25)): lcell(p)
for s,z in ((-1,4.3),(1,4.35),(-1,-2.75),(1,-2.8)): inst(ball(F_('cpw',(.80,.30,.26),bump=.3,coat=.4),4,(.34,.16,.26)),(2.95*s,.15,z)); [inst(rbcd(.13),(2.95*s+.13*math.cos(k*2.1),-.03,z+.09*math.sin(k*2.1)),(1.2+k,k,0)) for k in range(3)]
ME=spermd(.66); OB=[]; NA=30; OF=r.permutation(NA)/NA/4.*1.0
for j in range(NA):
    for i in range(4): OB.append((j/NA*2*np.pi+i*.035+r.uniform(-.02,.02),(i/4.+OF[j]+r.uniform(-.05,.05))%1,r.uniform(-1,1,3),[[inst(a_),inst(b_)] for a_,b_ in CM],[[inst(a_),inst(b_)] for a_,b_ in CM[1:]],[inst(ME[0]) for _ in range(2)]))
view=std((.5,-13.0,1.5),(0,0,.45),fs=3.2)
def frame(f):
    for t,p,v,O,O2,S in OB:
        k=(f/120.+p)%1; R=np.interp(k,[0,.08,.32,.55,.72,.86,1.],[2.50,2.50,2.02,1.62,1.20,.95,.42]); w=[1-ss(k,.12,.24),ss(k,.10,.24)*(1-ss(k,.46,.58)),ss(k,.46,.58)*(1-ss(k,.72,.82))]; grow=ss(k,0,.06)
        for i,(c_,n_) in enumerate(O):
            for side,(a_,b_) in ((0,(c_,n_)),)+(((1,O2[i-1]),) if i>0 else ()):
                da=0 if i==0 else (side-.5)*(.075+.05*(i==2)); th=t+da; pos=A_([R*math.cos(th),-.12-.03*v[1]-.05*i,R*math.sin(th)+C0[1]]); s=max(w[i],1e-3)*grow+1e-3; h=w[i]<.04; put(a_,pos,(0,v[0]*3,0),s=s,hide=h); put(b_,pos+A_([0,-SZ[i]*.36*s,0]),(0,v[0]*3,0),s=s,hide=h)
        sw=ss(k,.70,.80)*(1-ss(k,.955,1.)); free=ss(k,.84,.98)
        for side,o in enumerate(S): th=t+(side-.5)*.12; beat(o,ME,f*(24/120.*8) ,p*7+side*.37); rr=R+.06; put(o,A_([rr*math.cos(th),-.25-.25*free,rr*math.sin(th)+C0[1]]),(0,-th+free*.5*v[2],0),s=max(sw,1e-3),hide=sw<.03)
