# 0-95 starch: amylase cuts the glucose chain; 95-200 protein: trypsin wakes (its cap falls off) and cuts the chain of amino acids
exec(open(HERE+'/lib.py').read()); r=R3(4); view=std((.3,-13.0,1.0),(0,0,-.5),fs=.45); hx=hexring(.165); 
def chain(n,z0,seed,sp): t=(np.arange(n)-(n-1)/2)*sp; return np.column_stack([t,.12*np.sin(t*2.1+seed),z0+.34*np.sin(t*1.15+seed)+.10*np.sin(t*2.9)])
SA=chain(22,2.25,1,.36); SB=chain(20,.95,2.6,.36); PR=chain(26,-1.35,.5,.31)
def chainobj(P,kind): return [inst(hx if kind=='s' else ball(AAm((i*5+i*i)%7),3,b=.05,seed=i),s=1. if kind=='s' else .165) for i in range(len(P))]
A1,A2,A3=chainobj(SA,'s'),chainobj(SB,'s'),chainobj(PR,'p'); lk=ball(F_('lnk',(.80,.72,.60)),2,(1.4,.7,.7)); K1,K2,K3=[[inst(lk) for _ in range(len(P)-1)] for P in (SA,SB,PR)]
C1=[(8,26),(14,48),(4,68),(18,84)]; C2=[(11,34),(5,58),(16,76)]; C3=[(9,128),(17,146),(4,162),(13,176),(21,190)]
E1,E2=Jaw(F_('amy',(.34,.58,.74),bump=.3,nscale=6,coat=.35),.62,3),Jaw(F_('amy'),.62,8); E3=Jaw(F_('try',(.86,.46,.28),bump=.3,nscale=6,coat=.35),.62,5); cap=inst(blob(F_('cap',(.70,.72,.74),bump=.3,coat=.3),7,.22,4))
bg=LoopRed(0,(-9,9),(5,9),(-6,6)); fl=[(inst(ball(F_('chy',(.40,.25,.15),rough=.6,bump=.5,coat=.1),4,b=.12,seed=i)),r.uniform(-11,11),r.uniform(15,22),r.uniform(-12,12),r.uniform(.9,2.0),r.uniform(0,6)) for i in range(11)]
def go(P,B,K_,C,f,en,home,t0):
    D=0*P; dl=np.zeros((len(P),2))
    for c,t in C: g=ss(f,t,t+34); s=np.where(np.arange(len(P))>c,1,-1); D[:,0]+=.17*g*s; D[:,2]+=.10*g*s*(1 if c%2 else -1)*np.exp(-np.abs(np.arange(len(P))-c-.5)/6)
    Q=P+D; Q[:,2]+=.05*np.sin(f*.07+np.arange(len(P))*.35)
    for i,o in enumerate(B): put(o,Q[i],(0,.3*math.sin(f*.05+i),0))
    for i,o in enumerate(K_):
        t=[t for c,t in C if c==i]; k=1-ss(f,t[0]-2,t[0]+3) if t else 1.; m=(Q[i]+Q[i+1])/2; d=Q[i+1]-Q[i]; put(o,m,(0,-math.atan2(d[2],d[0]),0),s=.075*k+1e-4,hide=k<=.02)
    ws=[(t0,home)]; 
    for c,t in sorted(C,key=lambda q:q[1]): m=(Q[c]+Q[c+1])/2; ws+=[(t-7,m),(t+4,m)]
    ws.append((ws[-1][0]+16,ws[-1][1]+A_([1.5,-.2,1.7]))); p=ws[0][1]
    for (ta,a),(tb,b) in zip(ws[:-1],ws[1:]):
        if f>=ta: u=ss(f,ta,tb); p=a*(1-u)+b*u+A_([0,-.55,.0])*math.sin(np.pi*u)*min(1,np.linalg.norm(b-a))
    kk=max([ss(f,t-5,t)*(1-ss(f,t+3,t+9)) for c,t in C]+[0]); en.at(p+A_([0,-.02,0]),(0,np.pi/2,0),kk); return p
def frame(f):
    for o,x,y,z,s,ph in fl: put(o,(x+.25*math.sin(f*.02+ph),y,z+.25*math.cos(f*.017+ph)),(ph,f*.004,0),s)
    go(SA,A1,K1,C1,f,E1,A_([-3.4,-.6,4.4]),-6); go(SB,A2,K2,C2,f,E2,A_([3.6,-.6,-.2]),4); p=go(PR,A3,K3,C3,f,E3,A_([2.2,-.5,-3.6]),100)
    w=ss(f,98,118); put(cap,p+A_([.05,-.35,.42])*1.+A_([1.6,-.3,-1.1])*w,(0,2*w,0),s=1-.9*ss(f,112,140),hide=f>140)
