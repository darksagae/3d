# skin, cut open: small vessels leak blood into the skin and purple spots appear on the surface; a glass pressed on them does not make them fade. 0-159
exec(open(HERE+'/lib.py').read()); q=R3(8); X=np.linspace(-4.2,4.2,420); ZS=lambda x,y=0:1.55+.035*np.sin(3.1*x+1.3*y)+.02*np.sin(7*x-2*y); BL=lambda x:1.08+.16*np.sin(x*5.2+.6)
nz_=300; T=np.linspace(0,1,nz_); s0=ZS(X); Xg=np.repeat(X[:,None],nz_,1); Zg=s0[:,None]-T[None]*12.; x,z=Xg.ravel(),Zg.ravel(); n=nz(np.column_stack([x,z]),1.4,3); n2=nz(np.column_stack([x,z]),6,5); c=np.tile(A_([.84,.52,.46]),(len(x),1))*(1+.08*n+.05*n2)[:,None]; c=paint(c,sm((z-BL(x))/.05),(.50,.27,.18)); c=paint(c,np.exp(-((z-BL(x))/.05)**2)*.8,(.20,.09,.06)); c=paint(c,sm((-2.15+.15*np.sin(2*x)-z)/.10),(.92,.76,.40)); vm=vmat('sknf',rough=.5,bump=.16,ns=8,coat=.2,mott=.06); FC=cmesh('fc',np.column_stack([x,0*x-.6,z]),grid(420,nz_),np.clip(c,0,1),vm)
Y=np.linspace(-.6,5.2,150); Xt,Yt=np.meshgrid(X,Y,indexing='ij'); xt,yt=Xt.ravel(),Yt.ravel(); tc=np.tile(A_([.40,.215,.14]),(len(xt),1))*(1+.09*nz(np.column_stack([xt,yt]),3.5,4)+.05*nz(np.column_stack([xt,yt]),11,6))[:,None]; TP=cmesh('tp',np.column_stack([xt,yt,ZS(xt,yt)]),grid(420,150),tc,vmat('sknt',rough=.5,bump=.30,ns=16,coat=.15,mott=.06))
SP=[(-2.3,.0,.30,40),(-.2,-.15,.38,34),(1.9,.1,.32,48),(-1.2,1.3,.26,58),(.9,1.5,.34,52),(2.8,1.7,.24,66),(-2.9,2.2,.30,62),(-.2,2.9,.26,72),(1.7,3.2,.28,76),(-1.6,3.6,.24,80)]
vs=F_('cap',(.72,.16,.12),bump=.2,coat=.5); LO=[]
def P_(K,n=60): K=A_(K); return _PI(np.linspace(0,1,len(K)),K)(np.linspace(0,1,n))
for y in (-.62,): inst(tubed(P_([[-5,y,-1.45],[-2,y,-1.35],[0,y,-1.5],[2,y,-1.38],[5,y,-1.45]],90),.17,F_('art',(.70,.12,.09),bump=.2,coat=.5),14)); inst(tubed(P_([[-5,y,-1.86],[-1.5,y,-1.95],[1,y,-1.82],[5,y,-1.9]],90),.20,F_('ven',(.36,.12,.24),bump=.2,coat=.5),14))
for i,x0 in enumerate(np.linspace(-3.6,3.6,8)): K=P_([[x0-.18,-.66,-1.35],[x0-.22,-.66,-.2],[x0-.16,-.66,.62],[x0,-.66,.86],[x0+.16,-.66,.62],[x0+.24,-.66,-.3],[x0+.2,-.66,-1.8]]); inst(tubed(K,.055,vs,10)); LO.append((x0,K))
rb=rbcd(.085); LK=[]
for i in range(150): sx_,sy_,r_,t=SP[i%3]; x0,K=min(LO,key=lambda l:abs(l[0]-sx_)); p0=K[int(q.integers(18,42))]; a=q.uniform(0,6.283); d=q.uniform()**.5*r_*1.25; LK.append((inst(rb),p0,A_([sx_+d*math.cos(a),-.66-.05*q.uniform(),.52+.42*d*math.sin(a)/r_*.9]),t-22+34*q.uniform(),q.uniform(0,6,3)))
FL=[(inst(rb),LO[i%8][1],q.uniform(),q.uniform(0,6,3)) for i in range(48)]; dp=diplo_me(.055); GE=[(inst(dp),LO[i%8][1],q.uniform(),q.uniform(0,6,3)) for i in range(26)]
gl=see('glas',(.84,.93,.98),.07,rough=.02,coat=1.); a=np.linspace(0,2*np.pi,90); R0=1.55; GL=inst(data(np.concatenate([np.column_stack([R*np.cos(a),R*np.sin(a),0*a+z_]) for R,z_ in ((0,.0),(R0-.05,.0),(R0,.05),(R0+.22,3.4),(R0+.15,3.4),(R0-.07,.16),(0,.13))]),grid(7,90)[:,::-1],gl)); view=std((.3,-12.4,5.2),(0,.4,.1),fs=2.6)
dt=np.stack([np.hypot(xt-a_,yt-b_)+.10*nz(np.column_stack([xt,yt]),2.4,i) for i,(a_,b_,r_,t) in enumerate(SP)]); df=[np.hypot((x-a_)/r_/1.25,(z-.55)/.50)+.16*n2 for a_,b_,r_,t in SP[:3]]
def frame(f):
    view((.3,-11.6+.5*ss(f,20,80),6.6+.9*ss(f,30,90)),(0,.6,.05)); C=tc.copy(); D=c.copy(); pr=ss(f,104,120)
    bl=pr*(1-sm((np.hypot(xt-.05,yt-1.05)-1.40)/.10)); C=paint(C,bl*.30,(.62,.44,.34))
    for d,(a_,b_,r_,t) in zip(dt,SP): k=ss(f,t,t+34); C=paint(C,.93*k*(1-sm((d-r_*(.35+.65*k))/.05)),(.17,.015,.075))
    for d,(a_,b_,r_,t) in zip(df,SP): k=ss(f,t-16,t+24); D=paint(D,.62*k*(1-sm((d-k)/.25)),(.42,.03,.05))
    setc(TP,C); setc(FC,np.clip(D,0,1)); TP.data.update(); FC.data.update(); g=1-ss(f,84,108); put(GL,(.05+3.8*g,1.05,1.62+2.6*g),(0,.35*g,0))
    for o,K,u,r in FL+GE: s=(u+f/80.)%1; put(o,K[int(s*59)]+A_([0,-.055,0]),r+f*.05)
    for o,p0,p1,t,r in LK: e=ss(f,t,t+18); put(o,p0*(1-e)+p1*e+A_([0,-.055*(1-e),0]),r+e*2,max(ss(f,t,t+4),.01),hide=f<=t)
