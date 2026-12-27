# inside a liver cell. 0-45 the glycogen tree is whole; 20-60 glucagon (violet) lands on its receptor, a signal runs in; 60-239 enzymes (blue) cut sugar from the ends, it leaves through the gate into the blood below
exec(open(HERE+'/lib.py').read()); r=R3(7); ZM=-1.9; M_=Mem(x=(-4.6,4.7),y=(-1.3,3.0),h=.17,r=.088,col=(.80,.44,.36)); e0=empty((0,0,ZM)); [setattr(o,'parent',e0) for o,*_ in M_.o]
C0=A_([-.05,-.4,2.15]); gm=glucd(.082); B=[]; SEG=.285
def grow(p,a,n,gen):
    q=A_(p)
    for i in range(n):
        a+=r.normal(0,.09); q=q+SEG*A_([math.cos(a),0,math.sin(a)]); rad=np.hypot(q[0]-C0[0],q[2]-C0[2])
        if rad>2.75 or any(np.hypot(q[0]-w[0][0],q[2]-w[0][2])<.24 for w in B[:-1]): return
        B.append((q.copy(),gen,rad))
        if gen<4 and i in (2,): grow(q,a+.62,6,gen+1); a-=.42
for k in range(7): grow(C0+.12*A_([math.cos(k*.898),0,math.sin(k*.898)]),k*.898,6,0)
inst(blob(F_('ggn',(.56,.36,.62),bump=.3),9,.36,3),C0)
lk_=tubed([[-.5,0,0],[.5,0,0]],.035,F_('lnk',(.80,.66,.50)),6); BE=[]
for p,g_,rad in B: BE.append([inst(gm,p,(r.uniform(-.4,.4),r.uniform(0,6),0)),p,rad+r.uniform(0,.35),r.normal(0,1,3)])
BE.sort(key=lambda w:-w[2]); N=len(BE); NC_=int(N*.72); GX=[-2.55,2.35]
gt=F_('gt2',(.20,.56,.44),coat=.35); gd=beads([[s_*x,0,z] for s_ in (-1,1) for x,z in ((.20,.30),(.24,.02),(.24,-.30),(.19,-.58))],[.14,.15,.15,.13]*2,gt); [inst(gd,(x,-1.22,ZM-.02)) for x in GX]
rc=F_('gcr',(.70,.40,.22),coat=.35); [inst(beads([[-.16,0,-.95],[-.27,0,-.70],[-.12,0,-.45],[-.12,0,-.15],[-.12,0,.15],[.16,0,-.95],[.27,0,-.70],[.12,0,-.45],[.12,0,-.15],[.12,0,.15]],[.12,.13,.10,.11,.12]*2,rc),(x,-1.22,ZM)) for x in (-.55,.55)]
gc=beads(A_([[-.24,0,0],[-.08,0,.08],[.08,0,0],[.24,0,.07]]),.095,glow('ggo',(.62,.30,.98),.6),l=2); GC=[(inst(gc),A_([r.choice([-.55,.55]) if i<2 else -3.35+.60*i,-1.3,-3.35 if i<2 else -3.75-.55*(i%2)-.1*(i%3)]),i) for i in range(12)]
for i in (0,1): GC[i][1][0]=(-.55,.55)[i]; GC[i][1][2]=ZM-1.08
sg=ball(glow('sig',(1.,.72,.20),1.6),2,(.06,)*3); SG=[(inst(sg),i%2,r.uniform(),r.normal(0,1,3)) for i in range(26)]
ph=blob(F_('phs',(.20,.42,.74),bump=.2,coat=.4),9,.34,4); EN=[(inst(ph),i/5*2*np.pi+.5) for i in range(5)]
RB=[(inst(rbcd(.42)),r.uniform(),r.uniform(0,6,3),r.normal(0,1,3)) for _ in range(9)]
view=std((.6,-13.0,1.9),(.05,0,.35),fs=2.8)
def frame(f):
    for o,u,rt,v in RB: x=((u*12+f*.045)%12)-6; put(o,(x,.9+.4*v[0]*.5,-4.5+.45*v[2]),rt+f*.02)
    for o,p,i in GC: t=14+i*3; u=ss(f,t,t+30); s_=A_([-6.4-.3*i,-1.4,-4.2]); put(o,s_*(1-u)+p*u+.05*np.sin(f*.08+p+i)*(i>1),(0,(1-u)*f*.05,0),hide=f<t)
    for q,(o,i,u,v) in enumerate(SG): k=(f/34.+u)%1; b=f-34*k; put(o,A_([(-.55,.55)[i],-1.3,ZM+.35])+A_([1.3*v[0]*k,-.1,1.6*k+.1*v[2]]),s=1-ss(k,.7,1)+1e-3,hide=not 48+4*i<b<205)
    kk=ss(f,66,236)**.0*max(0,(f-70)/166.); on=ss(f,56,72)
    for o,a in EN: R=3.02-1.05*kk; a2=a+.0045*max(0,f-60)*7; w=(1-on)*1.2; put(o,C0+A_([(R+w)*math.cos(a2),-.35,(R+w)*.96*math.sin(a2)]),(f*.02,a,0),s=on+1e-3,hide=on<=0)
    for i,(o,p,rad,v) in enumerate(BE):
        t=70+i/NC_*158 if i<NC_ else 1e9; k=(f-t)/46.
        if k<=0: put(o,p,hide=False); continue
        g=GX[0 if p[0]<C0[0] else 1]; h=A_([g+.03*v[0],-1.24,ZM+.75]); side=A_([np.sign(p[0]-C0[0])*2.75+.25*v[0],-1.15,min(p[2],1.2)]); u=min(k/.55,1); q=p*(1-u)**2+2*side*u*(1-u)+h*u*u; w=ss(k,.55,.78); q=q+A_([0,0,-1.75*w]); d=max(0,k-.78); q=q+A_([7.5*d+0*g,-.05*d,-1.2*ss(k,.78,1.1)+.15*v[2]*min(1,d*5)]); put(o,q,(v[0]+f*.05*min(1,k*3),v[1],0),s=1,hide=q[0]>5.5)
