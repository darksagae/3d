# enzymes at work. MODE lock (0-200 one enzyme, close), rate (0-240 many enzymes: little, then more, then too much substrate), block (0-240 left: a look-alike in the pocket is pushed out by more substrate; right: a blocker elsewhere bends the pocket)
MD=os.environ.get('MODE','lock'); r=R3(6)
exec(open(HERE+'/lib.py').read())
if MD=='lock':
    view=std((.6,-11.2,2.0),(0,0,.45),fs=2.2); E=Enz((0,0,0),1.45); SS=[Sub() for _ in range(2)]; HT=[(inst(hot),r.uniform(0,6.28),r.uniform()) for _ in range(22)]; FL=[(Sub(),A_([r.uniform(-3.4,3.4),r.uniform(1.0,3.4),r.uniform(-3.4,4.4)]),r.uniform(0,6,3)) for _ in range(13)]
    def frame(f):
        for i,S in enumerate(SS):
            u=f/112.-i*.94
            if u<0 or u>1: [put(o,hide=True) for o in (S.a,S.b)]; continue
            sg=1 if i==0 else -1; c,q,br=cycle(E,S,u,f,A_([2.6*sg,-1.2,5.4]),A_([-3.9,-1.3,3.6]),A_([3.9,-1.3,3.2]),1.0,1.6*sg)
            for o,a,v in HT: k=ss(u,.44+.05*v,.62+.05*v); put(o,q+A_([math.cos(a),-.3,math.sin(a)])*(.2+.9*k),s=.055*math.sin(np.pi*k)+1e-3,hide=k<=0 or k>=1)
        if f>=111 and f/112.-.94>1 or f<0: E.pose(0,0,f)
        for S,p,ph in FL: S.at(p+.25*np.sin(f*.03+ph),ph+f*.012,.62)
elif MD=='rate':
    view=std((.6,-14.6,2.6),(0,0,.15),fs=2.); EP=[(x,.5*(j%2),z) for j,z in enumerate((2.55,.45,-1.65,-3.75)) for x in ((-2.05,0,2.05) if j%2==0 else (-1.05,1.05))]; EN=[Enz(p,.62) for p in EP]; PH=[r.uniform() for _ in EN]; SS=[Sub() for _ in EN]
    # number of working enzymes grows with the substrate: 3, 6, all
    T0=[4,0,60,24,86,70,10,96,64,100][:len(EN)]; FR=[(Sub(),A_([r.uniform(-3.5,3.5),r.uniform(-1.6,-.6) if i%3==0 else r.uniform(.9,2.8),r.uniform(-4.6,4.6)]),r.uniform(0,6,3),(i/90.)) for i in range(90)]; prd=[(inst(sub),inst(suB),A_([r.uniform(-3.6,3.6),r.uniform(.8,2.6),r.uniform(-4.6,4.6)]),r.uniform(0,6,3),r.uniform()) for _ in range(16)]
    def frame(f):
        for i,(E,S) in enumerate(zip(EN,SS)):
            t=(f-T0[i])/44.-0.*PH[i]
            if t<0: E.pose(0,0,f); [put(o,hide=True) for o in (S.a,S.b)]; continue
            n=int(t); u=t-n; q=R3(100*i+n); a,b,c=q.uniform(-1,1,3); cycle(E,S,u,f,E.p+A_([1.3*a,-1.6,2.0]),E.p+A_([-1.5,-1.7,1.3+.5*b]),E.p+A_([1.5,-1.7,1.3+.5*c]),1.0,a*2)
        lv=.10+.24*ss(f,54,92)+.66*ss(f,118,190)
        for S,p,ph,u in FR: k=ss(lv,u*.96,u*.96+.04); S.at(p+.28*np.sin(f*.035+ph)+A_([0,0,2.0*(1-k)]),ph+f*.012,.50*k+1e-3,hid=k<=0)
        for a,b,p,ph,u in prd: k=ss(f,40+170*u,70+170*u); [put(o,p+d+.2*np.sin(f*.03+ph),ph+f*.01,s=.50*k+1e-3,hide=k<=0) for o,d in ((a,A_([-.15,0,0])),(b,A_([.2,.3,.2])))]
else:
    view=std((.6,-14.2,2.4),(0,0,.1),fs=2.); EL,ER=Enz((0,0,1.75),1.02),Enz((0,0,-2.55),1.02); SL_,SR_=Sub(),Sub(); D=inst(drug); AO=inst(allo); FA=[(Sub(),A_([r.uniform(-3.2,3.2),r.uniform(-1.5,1.6),z0+r.uniform(.9,2.4) if abs(z0)<9 else 0]),r.uniform(0,6,3),r.uniform(),z0) for z0 in (1.75,-2.55) for _ in range(24)]; BQ=[(Sub(),r.uniform(0,6.28),r.uniform()) for _ in range(4)]
    for S,p,ph,u,z0 in FA:
        if abs(p[0])<1.3: p[0]=(1.3+abs(p[0]))*(1 if p[0]>0 else -1)
        p[2]=z0+r.uniform(-1.2,2.2)
    def frame(f):
        # above: competitive
        q=EL.p+PK*EL.k; i1=ss(f,6,34); o1=ss(f,128,156); d0=q+A_([2.4,-1.2,3.2]); dp=d0+(q-d0)*i1+A_([-3.6,-1.3,2.4])*o1; put(D,dp,(0,2.2*(1-i1)+1.2*o1+.02*math.sin(f*.2),0),s=EL.k*(1-ss(f,150,160)*.999),hide=f>=160)
        if f<156: EL.pose(.75*ss(f,30,42)*(1-ss(f,124,136)),0,f); k=(f%46)/46.; b=q+A_([.9*math.sin(f*.13),-1.0,1.15+.28*abs(math.sin(f*.16))]); SL_.at(b,A_([0,.5*math.sin(f*.12),0]),EL.k)
        else: t=(f-156)/44.; n=int(t); u=t-n; cycle(EL,SL_,u,f,q+A_([(.9*math.sin(156*.13)) if n==0 else -1.2,-1.0,1.4]),q+A_([-2.4,-1.3,1.4]),q+A_([2.4,-1.3,1.4]),1.,0)
        # below: a blocker at another place
        q2=ER.p+PK*ER.k; bn=ss(f,66,92); j=ss(f,40,72); s0=ER.p+A_([4.2,-1.2,-.8]); s1=ER.p+A_([1.12,-.62,-.62])*ER.k; put(AO,s0+(s1-s0)*j,(0,1.6*(1-j),0),s=1.15*ER.k)
        if f<44: cycle(ER,SR_,f/44.,f,q2+A_([-1.2,-1.0,2.0]),q2+A_([-2.4,-1.3,1.4]),q2+A_([2.4,-1.3,1.4]),1.,0)
        else: ER.pose(.55*bn,bn*.9,f); kk=ss(f,60,80); SR_.at(q2+A_([.55*math.sin(f*.13)-.2,-1.0,1.05+.30*abs(math.sin(f*.17))+1.8*(1-kk)]),A_([0,.6*math.sin(f*.12),0]),ER.k*max(kk,1e-3))
        for S,p,ph,u,z0 in FA: k=ss(f,92+40*u,116+40*u) if u>.22 else 1.; S.at(p+.20*np.sin(f*.04+ph)+A_([0,0,1.6*(1-k)]),ph+f*.013,.62*k+1e-3,hid=k<=0)
