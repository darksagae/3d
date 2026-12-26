# the real GABA-A receptor. MODE gaba 0-160: GABA docks, gate opens, chloride enters, gate closes | benzo 0-200: diazepam docks at alpha/gamma, gate opens more often
# barb 0-200: phenobarbital in the membrane, long openings, then open without GABA | flum 0-220: flumazenil displaces diazepam, then wears off
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','gaba'); FC='B' if MD=='barb' else 'D'; G=GabaA(FC); S_=G.site; ZT=0.12
def hole(x,y): return np.hypot(x,y)<1.55
Bil(top=-.55,th=1.55,hole=hole); q=R3(4)
SCH=dict(gaba=[(66,132)],benzo=[(8,16),(48,56)]+[(a,a+9) for a in range(86,200,18)],barb=[(8,16),(66,96),(106,136),(150,400)],flum=[(a-6,a+3) for a in range(8,70,18)]+[(110,118),(150,158)]+[(a,a+9) for a in range(192,240,18)])[MD]
op=lambda f:max(ss(f,a-3,a+3)*(1-ss(f,b-3,b+3)) for a,b in SCH)
cl=ball(glow('clm',(.22,.70,.16),.35),3,(.135,)*3); av=lambda p:np.hypot(p[0],p[1])<2.0 and p[2]<4.4
CL=Bg(cl,58,((-3.3,3.3),(-1.6,3.0),(-.15,4.9)),2,avoid=av); CI=Bg(cl,7,((-3.,3.),(-1.4,2.),(-5.0,-3.0)),8)
TR=[]; ix=sorted(range(58),key=lambda i:np.linalg.norm(CL.o[i][1]-A_([0,-.5,3.6])))
for a,b in SCH:
    for t in np.arange(a+1,min(b,235)-1,4 if b-a<12 else 6): 
        if len(TR)<46: TR.append((ix[len(TR)],float(t),A_([q.uniform(-2.4,2.4),q.uniform(-1.2,.8),q.uniform(-4.9,-3.1)])))
gm=molecule('gaba',(.95,.56,.12),.17); GB=Bg(gm,9,((-2.9,2.9),(-1.9,.5),(2.2,4.8)),5,avoid=lambda p:np.hypot(p[0],p[1])<1.7 and p[2]<3.5)
dz=molecule('diazepam',(.93,.80,.38),.13); fz=molecule('flumazenil',(.20,.74,.86),.13); pb=molecule('phenobarbital',(.86,.18,.52),.13)
sg=[S_['gED'],S_['gBA']] if FC=='D' else [S_['gBA'],S_['gED']]; out=lambda p,d:p*A_([1+d/np.hypot(*p[:2]),1+d/np.hypot(*p[:2]),1])
DR=[inst(dz) for _ in range(3)]; FZ=[inst(fz) for _ in range(3)]; PB=[inst(pb) for _ in range(6)]; view=std((.4,-13.6,2.2),(0,0,.1),fs=2.2); GL=G.c[FC][2]
def frame(f):
    k=op(f); G.set(k); CL.go(f); CI.go(f); GB.go(f)
    c=ss(f,0,46) if MD=='gaba' else 1.; view((.4,-13.4+4.4*(1-c),2.4+8.0*(1-c)),(0,0,.0+.45*(1-c))); alpha_of(GL,1-.90*(ss(f,26,50) if MD=='gaba' else 1))
    for i,t,e in TR:   # through the open pore only
        o=CL.o[i][0]; u=(f-t)/7.; p0=CL.pos(i,f); w=ss(f,t-26,t-7); tp=A_([0,-.05,3.5]); 
        if u<-1: p=p0*(1-w)+tp*w
        elif u<1: s_=(u+1)/2; p=A_([0,-.05,3.5-6.6*s_])
        else: w=ss(f,t+7,t+34); p=A_([0,-.05,-3.1])*(1-w)+(e+.15*A_([math.sin(f*.05+t),0,math.cos(f*.045+t)]))*w
        put(o,p)
    # GABA in its two pockets
    for j,(i,s0) in enumerate(zip((0,1),sg)):
        o=GB.o[i][0]; p0=GB.pos(i,f); r0=GB.rt(i,f); s1=out(s0,.16)
        w=dict(gaba=ss(f,36+6*j,58+6*j)*(1-ss(f,134+4*j,156+4*j)),benzo=1.,flum=1.,barb=1-ss(f,136,150))[MD]; put(o,p0*(1-w)+out(s1,1.2*math.sin(np.pi*w))*w,r0*(1-w)+A_([0,.4,0])*w)
    sd=S_['dzp']+A_([-.10,-.42,0])
    if MD!='barb':
        if MD=='gaba': w=[0,0,0]; hd=True
        elif MD=='benzo': w=[ss(f,54,82),0,0]; hd=False
        else: w=[1-ss(f,66,92)+ss(f,170,192),0,0]; hd=False
        for j,o in enumerate(DR): h=A_([[-2.55,-1.4,3.3],[2.3,-1.2,4.4],[-1.7,-1.2,4.7]][j])+.16*A_([math.sin(f*.05+j),0,math.cos(f*.043+j)]); put(o,h*(1-w[j])+out(sd,1.1*math.sin(np.pi*w[j]))*w[j],A_([f*.02+j,.3,f*.015])*(1-w[j])+A_([.2,.5,0])*w[j],hide=hd)
        for j,o in enumerate(FZ):
            v=ss(f,20+8*j,58+8*j); a_=[ss(f,66,92)-ss(f,150,172),0,0][j]; h=A_([[-2.6,-1.6,.75],[2.5,-1.3,3.4],[-2.2,-1.,5.9]][j]); h=h+A_([-3.5*(1-v) if h[0]<0 else 3.5*(1-v),0,0])+.14*A_([math.sin(f*.05+j),0,math.cos(f*.045+j)]); ex=ss(f,186,216); h=h+A_([-3.6 if h[0]<0 else 3.6,0,0])*ex; put(o,h*(1-a_)+out(sd,.25*math.sin(np.pi*a_))*a_,A_([f*.02+j,.3,f*.017])*(1-a_)+A_([.2,.4,0])*a_,hide=MD!='flum')
        for o in PB: put(o,hide=True)
    else:
        for o in DR+FZ: put(o,hide=True)
        T_=[S_['bCB']+A_([.12,-.45,0]),S_['tmBA']+A_([-.05,-.45,.0]),S_['tmBA']+A_([-.35,-.60,-.45]),S_['bCB']+A_([.35,-.55,-.5])]
        for j,o in enumerate(PB):
            a_=ss(f,(26,34,100,108,400,400)[j],(60,66,134,142,500,500)[j]); h=A_([[2.6,-1.5,1.4],[-2.6,-1.4,2.0],[-2.7,-1.5,4.0],[1.9,-1.6,3.6],[2.7,-1.2,4.6],[-1.6,-1.2,5.0]][j])+.15*A_([math.sin(f*.05+j),0,math.cos(f*.045+j)]); t=T_[min(j,3)]; put(o,h*(1-a_)+t*a_+A_([.5*(1 if h[0]>0 else -1),-.9,0])*math.sin(np.pi*a_),A_([f*.02+j,.3,f*.015])*(1-a_)+A_([.2,.4,0])*a_,hide=False)
