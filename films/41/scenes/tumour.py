# a cancer grows from one side and closes the tube; food stops above it. 0-140. A metal net (stent) opens the road, and tea and porridge pass. 145-240
exec(open(HERE+'/lib.py').read()); r=R3(6); view=std((.3,-13.4,1.6),(0,0,-.40),fs=2.8); E=Eso((-9.5,7.2)); backwall(); z=E.z; Z=E.Z; U=E.U; ZT=-.35; R0=1.40
nb=nz(np.stack([U*2.2,Z],-1).reshape(-1,2),3.2,11).reshape(U.shape); nb2=nz(np.stack([U*2.2,Z],-1).reshape(-1,2),8,12).reshape(U.shape)
wr=F_('wire',(.84,.86,.90),rough=.18,coat=1.,mottled=.04); NW=11; WR=[(inst(tubed(np.c_[np.zeros(90),np.zeros(90),np.linspace(0,1,90)],.03,wr,6)),i*2*np.pi/NW,sg) for i in range(NW) for sg in (-1,1)]; HL=2.75
fm=[F_('fo%d'%i,c,rough=.6,bump=.55,nscale=8,coat=.3) for i,c in enumerate(((.88,.72,.44),(.66,.42,.22),(.92,.84,.66)))]; q=R3(3); FO=[(inst(lump(30+i%6,1.,fm[i%3],.2,4)),q.uniform(-.65,.65),q.uniform(-.5,.1),i/22.,q.uniform(.18,.30),q.uniform(0,6,3)) for i in range(22)]
te=ball(F_('tea',(.58,.28,.08),rough=.08,coat=1.,mottled=.03),2); TE=[(inst(te),q.uniform(-1,1),q.uniform(-.6,.6),q.uniform(),q.uniform(.05,.10)) for _ in range(150)]
def frame(f):
    g=ss(f,2,132); op=ss(f,166,190); a=.16+1.0*g; k0=(U-.35)/(.30+1.55*g); k1=(Z-ZT-.25*np.sin(U*2))/(.45+1.75*g); m=np.exp(-(k0**2+k1**2)**1.5)*np.clip(1+.20*nb+.10*nb2,0,2); h=np.minimum(1.18*g**.8*m*np.clip(.80+.25*np.cos(U-.4),0,1.),1.20); ulc=np.exp(-(((U-.2)/.34)**2+((Z-ZT)/.62)**2)**2)*ss(f,60,130); h=h-.22*ulc
    q0=R0-h-E.folds(.05,9)*(1-np.clip(m,0,1)); Rs=(1.04+.12*sm((np.abs(z-ZT)-HL+.5)/.5))*np.where(np.abs(z-ZT)<HL+.05,1,0); q_=np.maximum(q0,np.maximum(q0,Rs[None])*op+q0*(1-op)); T_=np.clip(m*2.2,0,1)*(.4+.6*g)
    c=paint(E.base(),(T_*.95).ravel(),(.74,.44,.38)); c=paint(c,(T_*sm((nb+.2)/.8)*.6).ravel(),(.88,.74,.64)); c=paint(c,(T_*sm((nb2-.5)/.4)*.55).ravel(),(.52,.10,.10)); c=paint(c,(ulc*.8).ravel(),(.44,.10,.09)); E.go(q_,c,out=R0+.47+.42*g*np.exp(-((z-ZT)/1.5)**2)+.10*op*np.exp(-((z-ZT)/2.)**2))
    # stent slides down thin, then opens
    dn=ss(f,142,164); zc=ZT+(1-dn)*8.6; t=np.linspace(-1,1,90); Ra=.13+.87*op; Hh=HL*(1.14-.14*op)
    for o,ph,sg in WR: hide(o,f<142); an=ph+sg*t*np.pi*1.25; R_=Ra*(1+.13*op*np.clip((np.abs(t)-.80)/.2,0,1)); rebuild(o,np.c_[R_*np.cos(an),R_*np.sin(an)*.98,zc+t*Hh],.030,6)
    for o,x,y,u,s,rt in FO:   # solid food stops above the narrowing from picture 50 on; some slips away before
        t0=34+92*u; k=ss(f,t0,t0+18); zs=ZT+1.75+2.2*u-.2*g; zz=zs+(7.8-zs)*(1-k); cl=ss(f,136,150); zz=zz+cl*(8.6-zz)*(1 if True else 0); put(o,(x,y,zz),rt+A_([0,1.5*(1-k),0]),s=s,hide=f<t0 or cl>.98)
    for o,x,y,u,s in TE: t=(f-(190+34*u))/27.; zz=7.6-15.5*(.55*t+.45*t*t); put(o,(x*.78,y,zz),s=s,hide=t<0 or zz<-8)
