# one voltage-gated channel in the membrane, neighbours behind. MODE nav 0-219: sodium channel opens and locks, fires faster, phenytoin holds it locked, later one calm opening
# MODE tcal 0-179: T-type calcium channel beats, ethosuximide closes it
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','nav'); NA=MD=='nav'; q=R3(5); CX=0.
Bil(x=(-4.0,4.05),top=.75,th=1.5,hole=lambda x,y:np.hypot(x,y+.1)<1.12 or (y>2.0 and min(abs(x-2.3),abs(x+2.3))<.62 and abs(y-2.6)<.6))
c1,c2=((.80,.44,.14),(.90,.56,.22)) if NA else ((.20,.50,.60),(.30,.62,.70)); m1,m2=F_('nc1',c1,coat=.35),F_('nc2',c2,coat=.35)
class Ch:   # four parts: two in front half open like a door, two behind; gate at the bottom
    def __init__(s,p,k=1.):
        s.e=empty(p); s.e.scale=(k,)*3; s.h=[]
        for sx,sy,m in ((-1,-1,m1),(1,-1,m2),(-1,1,m2),(1,1,m1)):
            P=[[.34*sx,.24*sy,1.05],[.46*sx,.20*sy,.70],[.40*sx,.22*sy,.32],[.42*sx,.24*sy,-.06],[.38*sx,.22*sy,-.44],[.30*sx,.20*sy,-.80],[.62*sx,.10*sy,.15],[.64*sx,.12*sy,-.35],[.60*sx,.08*sy,.55]]
            s.h.append((inst(beads(P,[.30,.33,.33,.33,.32,.30,.27,.27,.25],m),par=s.e),sx,sy))
        s.open(0)
    def open(s,k): [put(o,((-.14+.24*k)*sx if sy<0 else (-.10+.18*k)*sx,(.08*k)*sy,0),(0,.10*k*sx,0)) for o,sx,sy in s.h]
C=Ch((CX,-.35,0)); BK=[Ch((x,2.6,0),.62) for x in (-2.3,2.3)]
plm=F_('plug',(.62,.14,.08),coat=.4); PL=inst(beads([[0,0,0],[.12,0,.10],[-.11,.02,.09],[.02,0,-.14]],[.22,.16,.16,.15],plm)); ch=obj(np.zeros((30*9,3)),grid(30,9),plm)
def chain(a,b): t=np.linspace(0,1,30)[:,None]; P=(1-t)**2*a+2*t*(1-t)*((a+b)/2+A_([.55,-.1,-.45]))+t**2*b; T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.cross(T,[0,1,0]); N/=np.linalg.norm(N,axis=1)[:,None]; B=np.cross(T,N); g=np.linspace(0,2*np.pi,9); setv(ch,(P[:,None]+.055*(np.cos(g)[None,:,None]*N[:,None]+np.sin(g)[None,:,None]*B[:,None])).reshape(-1,3))
ion=ball(glow('nai',(.98,.84,.12),.25) if NA else glow('cai',(.30,.80,1.),.9),3,(.125,)*3); OU=Bg(ion,70,((-3.2,3.2),(-1.5,3.0),(1.5,5.0)),2,avoid=lambda p:np.hypot(p[0],p[1])<1.0 and p[2]<2.0); IN=Bg(ion,6,((-3.,3.),(-1.4,1.5),(-5.0,-2.8)),8)
EV=[(12,24),(52,62),(74,84),(96,106),(204,214)] if NA else [(10,24),(42,56),(74,88)]; LK=[(20,42),(60,71),(82,93),(104,198),(212,400)]
op=lambda f:max(ss(f,a-3,a+2)*(1-ss(f,b-2,b+4)) for a,b in EV)
TR=[]; ix=sorted(range(70),key=lambda i:np.linalg.norm(OU.o[i][1]-A_([0,-.6,2.4])))
for a,b in EV:
    for t in np.arange(a+2,b-1,2.2 if NA else 2.0): TR.append((ix[len(TR)%70],float(t),A_([q.uniform(-2.8,2.8),q.uniform(-1.2,.8),q.uniform(-5.0,-2.2)])))
dm=molecule('phenytoin' if NA else 'ethosuximide',(.66,.40,.84) if NA else (.90,.40,.58),.125 if NA else .15); DR=[inst(dm) for _ in range(5)]; tD=112 if NA else 98; view=std((.35,-11.4,1.5),(0,0,-.05),fs=2.4); a0=C.h[1][0]
for o in (C.h[0][0],C.h[1][0]): pass
mg=[F_('ng1',c1,coat=.35),F_('ng2',c2,coat=.35)]
for (o,sx,sy),m in zip(C.h[:2],mg): o.data=o.data.copy(); o.data.materials[0]=m
def frame(f):
    k=op(f); C.open(k); [b.open(.9*op((f+37+20*i)%(215 if NA else 100)) if f<tD else 0) for i,b in enumerate(BK)]; OU.go(f); IN.go(f); [alpha_of(m,.42) for m in mg]
    if NA:
        l=max(ss(f,a,a+5)*(1-ss(f,b,b+7)) for a,b in LK); p=A_([1.05,-.75,-2.05])*(1-l)+A_([0,-.55,-1.02])*l; put(PL,p,(0,.6*(1-l),0)); chain(A_([.72,-.5,-.95]),p)
    else: put(PL,hide=True); ch.hide_render=True
    for j,(i,t,e) in enumerate(TR):
        o=OU.o[i][0]; p0=OU.pos(i,f); w=ss(f,t-20,t-4); u=np.clip((f-t+4)/8.,0,1); e_=ss(f,t+4,t+32); p=p0*(1-w)+A_([0,-.42,1.65])*w; p=p*(1-u)+A_([0,-.42,-1.55])*u; put(o,p*(1-e_)+(e+.12*A_([math.sin(f*.05+j),0,math.cos(f*.045+j)]))*e_)
    for j,o in enumerate(DR):
        a=ss(f,tD-34+4*j,tD-4+4*j); b=ss(f,tD-14,tD+6)*(1-(ss(f,186,202) if NA else 0)) if j==0 else 0; sg=-1 if j%2 else 1; h=A_([sg*(5.2-2.9*a-.3*j),-1.1,1.9+.65*j])+.13*A_([math.sin(f*.05+j),0,math.cos(f*.045+j)]); t_=A_([0,-.86,-.42 if NA else .05]); put(o,h*(1-b)+t_*b+A_([0,-.3,1.0])*math.sin(np.pi*b)*(1 if h[0]>0 else 1),A_([f*.02+j,.3,f*.015])*(1-b)+A_([.3,.5,0])*b)
