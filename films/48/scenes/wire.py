# two young nerve cells. left: thyroid hormone arrives, branches grow and touch a neighbour, signals run (from 170). right: no hormone, the branches stay short. 0..239
exec(open(HERE+'/lib.py').read()); r=R3(12); nm=F_('neu',(.56,.60,.78),bump=.25,nscale=5,coat=.3); n2=F_('neu2',(.50,.48,.56),bump=.3,nscale=5,coat=.15); SE=[]; PTH=[]
def cell(p,s,seed,m): e=empty(p); Cell(1.0,seed,mem=m,cyt=F_('ncy',(.78,.80,.93),rough=.5) if m is nm else F_('ncy2',(.70,.67,.74),rough=.5),nuc=((0,.05,.36,.36,0),),nucm=F_('nnu',(.40,.44,.70)),gran=((F_('nis',(.42,.44,.72)),22 if m is nm else 10,.04,.07),),feet=[((math.cos(a),0,math.sin(a)),.35,.05) for a in (.9,2.3,3.9,5.4)],rough=.04,par=e,l=5); e.scale=(s,)*3; return e
def branch(P0,a,L,R,t0,v,dep,m,side,q,trail):   # grows from t0 on with speed v (units per frame)
    P=[A_(P0)]; n=int(L/.10)
    for i in range(n):
        a+=q.normal(0,.10); p=P[-1]+.10*A_([math.cos(a),q.normal(0,.10),math.sin(a)]); p[1]=np.clip(p[1],-.15,.35)
        if side and p[0]*side<.55: a+=(.30 if (math.sin(a)>=0)==(side<0) else -.30)
        P.append(p)
    P=A_(P); rad=np.linspace(R,R*(.62 if dep else .30),n+1)
    for i in range(0,n-1,2): SE.append((inst(tubedr(P[i:i+4],rad[i:i+4],m,8)),t0+i*.10/v))
    tr=trail+[P]
    if dep: [branch(P[-1],a+s_*q.uniform(.32,.60),L*.80,R*.60,t0+L/v,v,dep-1,m,side,q,tr) for s_ in (-1,1)]
    else: PTH.append((np.vstack(tr),side))
A1,A2=A_([-1.75,0,1.0]),A_([1.85,0,1.0]); cell(A1,.90,3,nm); cell(A2,.80,7,n2); q=R3(5)
for a,L in ((1.05,1.15),(2.1,1.15),(3.6,.95),(4.6,1.25),(5.6,.9),(.15,.75)): branch(A1+.70*A_([math.cos(a),0,math.sin(a)]),a,L,.165,22,.026,2,nm,-1,q,[])
for a,L in ((1.2,.62),(2.5,.40),(4.4,.60),(5.7,.42)): branch(A2+.60*A_([math.cos(a),0,math.sin(a)]),a,L,.13,30,.010,0,n2,1,q,[])
NB=[(-3.35,.45,5.2),(-.85,.45,5.3),(-3.4,.45,-3.1),(-1.0,.45,-3.2)]
for i,p in enumerate(NB):
    cell(p,.72,20+i,nm); d=A1-A_(p)
    for w in (-.55,0,.55): a=math.atan2(d[2],d[0])+w; branch(A_(p)+.52*A_([math.cos(a),0,math.sin(a)]),a,.80,.11,-200,1.,1,nm,-1,q,[])
for i,p in enumerate([(3.3,.45,5.1),(1.0,.45,-3.1)]): cell(p,.66,30+i,n2); a=math.atan2(1.-p[2],1.85-p[0]); branch(A_(p)+.48*A_([math.cos(a),0,math.sin(a)]),a,.45,.10,-200,1.,0,n2,1,q,[])
h4=hormd(4,.052); HO=[(horm(h4),r.uniform(),r.normal(0,1,3),r.uniform(0,6.28)) for _ in range(20)]
sb=ball(glow('spk',(1.,.92,.62),3.),2,(.08,)*3); PL=[p for p,s in PTH if s<0]; SP=[(inst(sb),PL[i%len(PL)],r.uniform()) for i in range(46)]
view=std((.4,-13.0,1.9),(0,0,.80),fs=2.8)
def frame(f):
    for o,t in SE: g=ss(f,t,t+9); put(o,hide=g<=.02) 
    for e,u,v,a in HO: k=(f/80.+u)%1; s=A_([-3.9+.3*v[0],-1.2,1.0+2.6*v[2]*.6]); t=A1+A_([.45*math.cos(a),-.60,.45*math.sin(a)]); w=sm(k); put(e,s*(1-w)+t*w,(0,v[1]*3+f*.03,0),s=ss(k,0,.1)*(1-ss(k,.88,1))+1e-3)
    ac=ss(f,172,196)
    for o,P,u in SP: k=(f/34.+u)%1; n=k*(len(P)-1); i=int(min(n,len(P)-2)); p=P[i]+(P[i+1]-P[i])*(n-i); put(o,p+A_([0,-.17,0]),s=ac*ss(k,0,.08)*(1-ss(k,.9,1))+1e-3,hide=ac<=0)
