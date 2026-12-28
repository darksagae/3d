# an islet among the acini. 0-60 healthy; 60-240: T cells enter and kill the beta cells, the alpha cells stay
exec(open(HERE+'/lib.py').read()); r=R3(11)
def pack(n,Rx,Rz,d,seed,avoid=()):
    q=R3(seed); P=q.uniform(-1,1,(n,2))*[Rx,Rz]
    for _ in range(400):
        D=P[:,None]-P[None]; L=np.linalg.norm(D,axis=2)+np.eye(n)*9; P=P+.25*(D/L[...,None]*np.clip(d-L,0,1)[...,None]).sum(1); k=np.hypot(P[:,0]/Rx,P[:,1]/Rz); P=P/np.maximum(1,k)[:,None]*.999-.004*P
    return P
AC=pack(74,5.2,7.2,1.42,3); AC=AC[np.hypot(AC[:,0]/2.75,(AC[:,1]-.3)/2.75)>1]   # centres of the acini around the islet
ang=lambda x,z,p:np.arctan2(z-p[1],x-p[0])
def col(x,z,d):
    x0,z0=x,z; q_=np.column_stack([x,z]); x=x+.13*nz(q_,1.6,21)+.03*nz(q_,7,22); z=z+.13*nz(q_,1.6,23)+.03*nz(q_,7,24)
    D=np.hypot(x[:,None]-AC[None,:,0],z[:,None]-AC[None,:,1]); i=D.argmin(1); d1=D[np.arange(len(x)),i]; D[np.arange(len(x)),i]=9; ed=D.min(1)-d1; n=nz(np.column_stack([x,z]),9,2); th=np.arctan2(z-AC[i,1],x-AC[i,0]); w=(th/(2*np.pi)*8+i*.37)%1
    c=mix((.94,.60,.56),(.60,.36,.62),np.clip((d1-.22)/.42,0,1)); c=c*(1+.05*n)[:,None]; c=paint(c,(d1<.09),(.98,.88,.80)); c=paint(c,(d1<.40)*(n>.9),(.80,.26,.30)); c=paint(c,(np.abs(w-.5)>.46)*(d1>.12)*.7,(.90,.72,.76)); c=paint(c,(((w-.5)/.16)**2+((d1-.52)/.10)**2<1),(.30,.12,.34)); c=paint(c,ed<.05+.03*nz(q_,2,25),(.96,.84,.80))
    rr=np.hypot(x0,z0-.3); c=c*(.80+.24*np.clip(ed/.35,0,1))[:,None]; c=paint(c,sm((2.72-rr+.10*np.sin(th*5))/.12),(.90,.74,.72)*A_([1,1,1])); return c
section((-4.6,4.6),lambda x,y:0*x+7.,-7.,col,y=0,nx=560,nz_=800,back=1.)
P=pack(40,2.25,2.25,.70,8)+[0,.3]; AL=[i for i in range(40) if i%7 in(2,5)][:10]; CE=[]
gb=F_('gb',(.98,.62,.10),coat=.3); ga=F_('ga',(.62,.10,.16),coat=.3)
for i,p in enumerate(P):
    al=i in AL; c=Cell(.36,i+3,mem=F_('am' if al else 'bm',(.86,.44,.30) if al else (.44,.56,.80),bump=.3),cyt=F_('ac_' if al else 'bc_',(.96,.62,.44) if al else (.62,.74,.94),rough=.55,coat=.1),nuc=((.05,.1,.40,.38,0),),gran=((ga if al else gb,20,.06,.09),),rough=.05,l=4); c.at((p[0],-.30,p[1])); CE.append((c,p,al))
cv=F_('cap',(.72,.12,.10),coat=.4)   # capillaries that wind between the cells
for k,(a,b) in enumerate((((-2.9,2.2),(2.8,-1.2)),((-2.7,-1.6),(2.6,1.9)),((-.4,3.2),(.3,-2.8)))): 
    u=np.linspace(0,1,70); Q=np.outer(1-u,a)+np.outer(u,b); 
    for _ in range(60): D=Q[:,None]-P[None]; L=np.linalg.norm(D,axis=2); Q=Q+.1*(D/L[...,None]*np.clip(.40-L,0,1)[...,None]).sum(1); Q[1:-1]=.25*Q[:-2]+.5*Q[1:-1]+.25*Q[2:]
    tube(np.column_stack([Q[:,0],-.20+0*u,Q[:,1]]),.085,cv,10)
BE=[i for i in range(40) if i not in AL]; o_=sorted(BE,key=lambda i:-np.hypot(*(P[i]-[0,.3]))+r.uniform(0,.9)); T0={i:92+k*4.1 for k,i in enumerate(o_)}; keep=o_[-2:]
TC=[lymphocyte(.21,i,col=(.46,.70,.50),l=4) for i in range(16)]; TP=[]
for j in range(16): h=[i for i in o_[j::16] if i not in keep]; a=j/16*2*np.pi+r.uniform(-.2,.2); TP.append((A_([4.6*math.cos(a),.3+7.4*math.sin(a)]),h))
view=std((.5,-13.5,1.2),(0,0,.15),fs=2.5)
def frame(f):
    for i,(c,p,al) in enumerate(CE):
        u=0 if al or i in keep else ss(f,T0[i],T0[i]+26); q=1+.03*math.sin(2*np.pi*f/60+i); c.at((p[0],-.30+.25*u,p[1]),sc=q*(1-.92*u)); hide(c.e,u>.985)
    for j,(c,(s,h)) in enumerate(zip(TC,TP)):
        K=[(58+j*1.5,s)]
        for i in h: d=s-P[i]; d=d/np.linalg.norm(d); K+=[(T0[i]-8,P[i]+d*.34),(T0[i]+14,P[i]+d*.22)]
        t=[k[0] for k in K]; q=A_([k[1] for k in K]); w=np.searchsorted(t,f); 
        if w==0: p=q[0]
        elif w>=len(t): p=q[-1]
        else: u=ss(f,t[w-1],t[w]); p=q[w-1]*(1-u)+q[w]*u
        z=ss(f,40,44); c.at((p[0]+.03*math.sin(f*.2+j),-.80,p[1]+.03*math.cos(f*.17+j)),(0,f*.02+j,0),sc=max(.01,z)); hide(c.e,z<=.01)
