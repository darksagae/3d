# the filter: a ball of capillaries in its cup, cut open. 0..119 loop: blood flows, golden fluid is pressed out and enters the tube.
# 120..220: a painkiller lets the entrance artery close; the ball gets pale and the fluid nearly stops
exec(open(HERE+'/lib.py').read()); r=R3(11); G=A_([.35,0,.85]); RG=2.05; cupm=F_('cup',(.88,.56,.48),bump=.35,nscale=3.5,mottled=.25)
v,f=ico(5); w=1+.03*nz(v,2.5,2); a_=np.arctan2(v[:,2],v[:,0]); ap=np.hypot(v[:,1],v[:,2]); V=v*(RG*w)[:,None]*A_([1,.8,1]); hol=((v[:,0]>0)&(ap<.27))|((v[:,0]<0)&(ap<.30)); k=(v[:,1]>-.02)&~hol; obj(V+G,f[k[f].all(1)][:,::-1],cupm)
for s0,s1 in ((.30,np.pi-.32),(np.pi+.32,2*np.pi-.30)):
    a=np.linspace(s0,s1,120); e=np.column_stack([np.cos(a),0*a,np.sin(a)]); R=RG*(1+.03*nz(e,2.5,2)); tube(G+e*R[:,None],.085,F_('cupr',(.93,.66,.58),bump=.25),10)
# start of the proximal tubule, cut open, with its brush border
xs=np.linspace(0,3.2,60); aa=np.linspace(0,np.pi,40); X,Aa=np.meshgrid(xs,aa,indexing='ij'); rr=.56+.05*np.sin(X*3)
pcm=F_('pcw',(.93,.52,.36),bump=.45,nscale=6); pc=lambda q:np.stack([G[0]+RG*.955+X,q*np.sin(Aa),G[2]+q*np.cos(Aa)],-1).reshape(-1,3); obj(pc(rr),grid(60,40),pcm)
for s_ in (1,-1): tube(np.column_stack([G[0]+RG*.955+xs,0*xs,G[2]+s_*(.60+.05*np.sin(xs*3))]),.11,F_('pcr',(.90,.46,.32),bump=.3),10)
bk=obj(A_([[-9,2.6,-10],[9,2.6,-10],[9,2.6,11],[-9,2.6,11]],float),A_([[0,1,2,3]]),F_('bk',(.50,.20,.17),bump=.5,nscale=1.5,mottled=.4,coat=0,rough=.9))
# capillary loops: all start at the entrance artery and end at the exit artery, on the left (vascular pole)
IN=A_([-1.72,-.05,1.20]); OUTP=A_([-1.72,-.05,.50]); PA=curve([[-5.2,.1,3.3],[-3.9,.05,2.5],[-2.7,0,1.75],IN],60); PE=curve([OUTP,[-2.7,0,.05],[-3.9,.05,-.85],[-5.2,.1,-1.8]],60); LP=[]; NL=11
for j in range(NL):   # petals: out along one side, back along the other, spread over the whole cup at different depths
    t_=math.radians(-56+112*j/(NL-1)); y=(-.62,.30,-.05,.72)[j%4]; L_=3.42*math.cos(t_)**1.05*(1 if y<.5 else .92); O_=A_([-1.42,0,.85]); u=A_([math.cos(t_),0,math.sin(t_)]); w_=A_([-math.sin(t_),0,math.cos(t_)]); wd=.27; P_=lambda l,s_,dy=0:O_+u*l*L_+w_*s_*wd+A_([0,y*min(1,l*2.2)+dy,0])
    pts=[IN,P_(.17,.35),P_(.36,.9+r.normal(0,.3),.05),P_(.58,1.0+r.normal(0,.3),-.12),P_(.80,1.15,.08),P_(.955,.45,.0),P_(.945,-.55,.02),P_(.78,-1.05,-.10),P_(.57,-.75+r.normal(0,.3),.12),P_(.36,-.8,-.05),P_(.17,-.35),OUTP]; LP.append(curve(pts,150))
cw=see('cw',(.92,.36,.30),.24,rough=.3,coat=.4); LO=[]; th=np.linspace(0,2*np.pi,15)
def ring(P,rad,n=15):
    T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.cross(T,[.13,.97,.21]); N/=np.linalg.norm(N,axis=1)[:,None]; B=np.cross(T,N); return (P[:,None]+np.broadcast_to(rad,len(P))[:,None,None]*(np.cos(th)[None,:,None]*N[:,None]+np.sin(th)[None,:,None]*B[:,None])).reshape(-1,3)
LO=[obj(ring(P,.165),grid(150,15),cw) for P in LP]; aw=see('aw',(.86,.24,.18),.26,rough=.3,coat=.6); OA,OE=obj(ring(PA,.42),grid(60,15),aw),obj(ring(PE,.31),grid(60,15),aw)
mus=F_('mus',(.82,.30,.26),bump=.4,nscale=10); MR=[]
for P,R0_,k in ((PA,.45,0),(PE,.34,1)):
    for i in range(20,56,6):
        t=P[i+1]-P[i-1]; t/=np.linalg.norm(t); z=Vector((0,0,1)).rotation_difference(Vector(t)).to_euler(); q=np.linspace(0,2*np.pi,40); MR.append((inst(tubed(np.column_stack([np.cos(q),np.sin(q),0*q]),.085,mus,9),P[i],z),R0_,k,i))
# podocytes: cells that sit on the capillaries and hold them with their feet
pm=F_('pod',(.62,.44,.74),bump=.35,nscale=5); 
for j in range(9):
    P=LP[(j*4)%NL]; i=int(48+50*((j*.37)%1)); c=P[i]; o=c-G; o=o/np.linalg.norm(o); o[1]=min(o[1],-.35); o/=np.linalg.norm(o); q=c+o*.24; inst(ball(pm,3,(.20,.15,.17),b=.06,seed=j),q); 
    for m_ in (-22,-12,12,22):
        e_=P[int(np.clip(i+m_,2,147))]; h=e_+o*.17; tube(curve([q,(q+h)/2+o*.07,h,e_+A_([o[2]*.18,o[1]*.14,-o[0]*.18])],24),.045,pm,7)
# the returning tube touches the pole between the two arteries (macula densa)
q=np.linspace(0,2*np.pi,15)[:-1]; [inst(ball(F_('md',(.95,.62,.30),bump=.2),3,(.10,.30,.10)),(-2.62+.30*math.cos(b),.05,.88+.30*math.sin(b))) for b in q]; [inst(ball(F_('mdn',(.40,.16,.34)),2,(.045,.06,.045)),(-2.62+.30*math.cos(b),-.25,.88+.30*math.sin(b))) for b in q]
rme=rbcd(.135,F_('rbg',(.62,.012,.012),bump=.2,nscale=9,coat=.15)); FP=[arcl(np.vstack([PA[:-1],P,PE[1:]]),500) for P in LP]; NC=16; FA=[float(np.argmin(np.linalg.norm(Q-IN,axis=1))/499) for Q in FP]
CE=[(inst(rme),j,i,r.normal(0,1,3),r.uniform()) for j in range(NL) for i in range(NC)]; gd=ball(glow('gold2',(1.,.50,.03),.9),2); W=[(inst(gd),r.integers(NL),r.integers(25,125),r.uniform(),r.normal(0,1,3),r.uniform(.7,1.2)) for _ in range(170)]
view=std((.4,-11.8,1.9),(0,0,.25),fs=20)
def ph(f): return f/120. if f<120 else 1+ (f-120)/120.-.62*(max(0,f-120)-30*(1-math.exp(-(f-120)/30.)))/120.
def frame(f):
    s=ss(f,125,170); ra=.42-.25*s; e=PA[:,0]; prof=1-(1-ra/.42)*sm((e+4.6)/1.2)*(1-.55*sm((e+1.95)/.25)); setv(OA,ring(PA,.42*prof)); g=1-.22*s
    for o,P in zip(LO,LP): setv(o,ring(P,.165*g))
    for o,R0_,k,i in MR: o.scale=(R0_*(prof[i] if k==0 else 1),)*2+(1,); 
    p_=ph(f)*4/NC
    for o,j,i,v_,u in CE:
        v_=CE[j*NC+i%4][3]   # every fourth cell is alike, so the loop closes
        k=i/NC+j*.618/NC+p_; wr=int(k)-0; k%=1; 
        born=f>=120 and (k<(p_-ph(130)*4/NC)) and u<.62; x=on(FP[j],k); wid=.24 if k<FA[j] else .028; wid*= (ra/.42) if k<FA[j] else g
        if k>FA[j]+.0 and np.linalg.norm(x-OUTP)>0 and x[0]<-1.72 and k>.5: wid=.13
        q=v_/max(1,np.linalg.norm(v_)); put(o,x+q*wid,CE[j*NC][3]*2+k*(14+j),hide=born)
    n=1-.86*ss(f,140,195)
    for i,(o,j,m_,u,v_,sp) in enumerate(W):
        k=(u+f/120.)%1; c=LP[j][m_]; d=c-G; d[1]=-abs(d[1])-.25; d/=np.linalg.norm(d); a0=c+d*(.15+.45*sm(k/.25)); a0[1]=min(a0[1],.6); h_=a0-G; h_[1]=0; hn=np.linalg.norm(h_); a0=a0-h_*max(0,1-1.78/hn); m1=A_([G[0]+RG*.8,-.35,G[2]])+v_*A_([.1,.1,.17]); en=A_([4.6,-.15,G[2]])+v_*A_([0,.08,.14])
        p=a0 if k<.25 else (a0*(1-sm((k-.25)/.4))+m1*sm((k-.25)/.4) if k<.65 else m1*(1-(k-.65)/.35)+en*(k-.65)/.35); put(o,p,s=.052*sp*min(1,k*12)+1e-4,hide=(i/170.>n and f>=120 and (u+f/120.)%1<((f-140)/120. if f>140 else 0)))
