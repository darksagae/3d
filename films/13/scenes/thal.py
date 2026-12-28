# young red cell in the marrow (0-180): alpha chains (orange) find too few beta chains (violet). the lonely ones pile up in brown lumps, the skin blisters, the cell dies
exec(open(HERE+'/lib.py').read()); r=R3(18); R=2.05; S=A_([0,0,.75]); C=eryth(1,R=R,seed=4,l=5); put(C.e,S); YF=C.cut
al=ball(F_('alp',(.92,.42,.16),bump=.3,nscale=6,coat=.3),2,(.105,)*3,b=.06); be_=ball(F_('bet',(.42,.24,.72),bump=.3,nscale=6,coat=.3),2,(.105,)*3,b=.06); vm=vmat('alv',rough=.5,bump=.3,ns=7,coat=.2); vb,fb=ico(2)
NU=.60; 
def spot(lo=.70,hi=.90): a=r.uniform(0,6.28); q=r.uniform(lo,hi)*R; return A_([q*math.cos(a),YF-.10,q*math.sin(a)])
LU=[]
while len(LU)<7:
    a=len(LU)*2*np.pi/7+r.uniform(-.2,.2); q=r.uniform(.72,.80)*R; LU.append(A_([q*math.cos(a),YF-.12,q*math.sin(a)]))
AL=[]; 
for i in range(133):
    o=cmesh(f'al{i}',vb*.105,fb,np.tile(A_([.92,.42,.16]),(len(vb),1)),vm); v=r.normal(0,1,3); v/=np.linalg.norm(v); AL.append((o,spot(.64,.9),LU[i%7]+v*A_([.24,.16,.24])*r.uniform(.4,1)**.5,r.uniform(0,86),r.uniform(0,6,3),r.uniform(16,34)))
TE=[]   # the few that find a partner
for i in range(7):
    a=(i+.5)*2*np.pi/7; c=A_([.80*R*math.cos(a),YF-.12,.80*R*math.sin(a)]); TE.append([(inst(al if k<2 else be_),c+A_([(-1)**k*.085,0,(.085 if k in (0,3) else -.085)]),c*A_([.95,1,.95])+np.clip(r.normal(0,.22,3),-.3,.3)*A_([1,0,1]),6+i*8,r.uniform(0,6)) for k in range(4)])
BG=[]
for i,(x,y,z,s) in enumerate(((-2.9,2.6,4.0,1.0),(2.6,2.2,4.1,1.1),(-3.3,2.4,-1.6,1.05),(3.3,2.8,-1.5,1.0),(.2,3.0,-3.4,1.1),(-2.5,4.6,-4.6,1.1),(2.9,4.6,-4.4,1.0),(0,4.4,5.6,1.1),(-4.0,4.2,1.6,1.),(4.1,4.4,1.7,1.1))): BG.append((clone(proto(eryth(i%3,R=s,seed=20+i))),A_([x,y,z]),r.uniform(0,6)))
fog(1.9,.42); view=std((.4,-12.0,1.6),(0,0,.6),fs=1.8); LB=[None]*len(AL); BL=[r.normal(0,1,3) for _ in range(9)]; BL=[b/np.linalg.norm(b)*1. for b in BL]
def frame(f):
    d=ss(f,108,172); bl=ss(f,96,140); sh=1-.30*d
    def df(V):
        n=V/(np.linalg.norm(V,axis=1)[:,None]+1e-9); q=np.linalg.norm(V,axis=1)/R; k=np.ones(len(V))*sh*(1+.008*math.sin(f*.08))
        for i,b in enumerate(BL): u=A_([b[0],b[1]*.3-.1,b[2]]); u/=np.linalg.norm(u); k=k+.24*bl*(.75+.25*math.sin(f*.09+i*2))*np.exp((n@u-1)/.022)*np.clip(q*2.2-1.2,0,1)
        W=V*k[:,None]; W[:,1]=V[:,1]*sh; return W
    C.deform(df)
    for i,(o,a,b,t0,ph,T) in enumerate(AL):
        s=ss(f,t0-4,t0+4); k=ss(f,t0+T,t0+T+34); w=.05*(1-k)*A_([math.sin(f*.08+ph[0]),0,math.cos(f*.07+ph[1])]); q=(a+w)*(1-k)+b*k; put(o,S+q*A_([sh,1,sh])+A_([0,(1-sh)*-YF*-1*0,0]),ph,s=s+1e-3,hide=s<.01); c=ss(f,t0+T+24,t0+T+60)
        if LB[i]!=c: setc(o,np.tile(A_([.92,.42,.16])*(1-c)+A_([.24,.11,.045])*c,(len(vb),1))); LB[i]=c
    for g in TE:
        for o,p,st,t0,ph in g: k=ss(f,t0+8,t0+40); s=ss(f,t0-4,t0+4); q=st*(1-k)+p*k; q[1]=YF-.12; put(o,S+q*A_([sh,1,sh])+.03*A_([math.sin(f*.05+t0),0,math.cos(f*.05+t0)]),s=s+1e-3,hide=s<.01)
    for e,p,ph in BG: put(e,p+.06*A_([math.sin(f*.035+ph),0,math.cos(f*.03+ph)]),(0,.1*math.sin(f*.03+ph),0))
