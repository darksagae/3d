# between the follicles. 0-40 a few C cells (blue-violet) sit at the edge of the follicles; 40-200 they multiply into nests, pink amyloid lies between them, follicles are pressed away
exec(open(HERE+'/lib.py').read()); r=R3(9)
FC=[(-1.75,3.55,1.12),(.85,3.75,1.3),(3.15,2.6,1.1),(-2.75,1.35,1.05),(-.25,1.25,1.2),(2.2,.35,1.1),(-1.75,-1.0,1.15),(.65,-1.35,1.1),(3.2,-1.9,1.),(-3.6,-2.6,1.),(-.85,-3.3,1.1),(1.7,-3.5,1.1),(-3.6,4.9,1.),(-.4,5.9,1.),(2.6,5.1,1.1)]
bgm=vmat('bgm',rough=.55,bump=.25,ns=3); X,Z=np.linspace(-5,5,300),np.linspace(-7.5,7.5,440); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); q=np.column_stack([Xg.ravel(),Zg.ravel()]); c0=np.tile(A_([.64,.30,.29]),(len(q),1))*(1+.10*nz(q,1.4,3))[:,None]; c1=np.tile(A_([.96,.66,.68]),(len(q),1))*(1+.07*nz(q,2.4,6))[:,None]; BG=cmesh('bg',np.column_stack([q[:,0],.55+0*q[:,0],q[:,1]]),grid(300,440),c0,bgm)
FO=[Fol((x,0,z),R,15,seed=30+i,l=4,dep=.5,cut=-.3,ph=.3*i) for i,(x,z,R) in enumerate(FC)]; M0=A_([-.2,.75]); dq=np.hypot(q[:,0]-M0[0],(q[:,1]-M0[1])*.85)+.35*nz(q,1.1,9)
CM=F_('ccm',(.42,.40,.74),bump=.3,coat=.3); CN=F_('ccn',(.20,.13,.36)); GR=F_('ccg',(.96,.88,.55)); cb=ball(CM,3,(.20,.15,.15),b=.06); nb=ball(CN,2,(.10,.05,.085)); gb=ball(GR,2,(.026,)*3); q_=R3(4)
def cc(): e=empty(); inst(cb,par=e); inst(nb,(-.04,-.12,0),par=e); [inst(gb,(.06+.05*math.cos(k*1.3),-.135,.075*math.sin(k*1.3)),par=e) for k in range(5)]; return e
NEST=[(M0+A_([1.02*(a+.5*(b%2)),.93*b])) for b in range(-3,4) for a in range(-3,4)]; NEST=[n for n in NEST if np.hypot(n[0]-M0[0],(n[1]-M0[1])*.8)<2.75]; PT=[]
for n in NEST:
    P=[]
    for _ in range(500):
        a=q_.uniform(0,6.28); d=.40*q_.uniform()**.5; p=n+[d*math.cos(a),d*math.sin(a)*.9]
        if len(P)<7 and all(np.hypot(*(p-w))>.255 for w in P): P.append(p)
    PT+=[(p,n) for p in P]
PT.sort(key=lambda w:np.hypot(*(w[0]-M0))); CE=[(cc(),p,n,42+148*(i/len(PT))**.8,q_.uniform(0,6.28)) for i,(p,n) in enumerate(PT)]
SEED=[(-.98,2.55),(1.02,2.30),(-1.45,.55),(.98,.95),(-.55,-.25),(-2.95,-.05),(2.25,-1.0)]; C0_=[(cc(),A_(p),a) for p,a in zip(SEED,(.4,2.2,1.2,2.6,.1,1.9,.8))]
ct=ball(glow('cal',(.55,.50,1.),.7),2,(.04,)*3); CT=[(inst(ct),i%7,q_.uniform(),q_.normal(0,1,3)) for i in range(36)]
view=std((.5,-13.0,1.3),(0,0,.45),fs=3.)
def frame(f):
    u=ss(f,45,200); R_=3.2*u; w=np.clip((R_-dq)/.5,0,1)*(R_>.05); setc(BG,mix(0*c0[0],0*c0[0],w)*0+c0*(1-w)[:,None]+c1*w[:,None])
    for i,F in enumerate(FO):
        x,z,R=FC[i]; d=A_([x,z])-M0; L=np.hypot(d[0],d[1]*.85); p=max(0,min(1,(R_+R*.75-L)/1.9)); near=L<2.7; F.set(R*.27,0,ks=1-(.985 if L<2.35 else .45)*p); hide_=bool(p>.97 and L<2.35)
        for o1,o2 in F.O: o1.hide_render|=hide_; o2.hide_render|=hide_
        F.P.hide_render=hide_
        for n in F.N: n.hide_render|=hide_
    for e,p,a in C0_: put(e,(p[0],-.62,p[1]),(0,a,0))
    for e,p,n,t,a in CE: s=ss(f,t,t+16); put(e,(p[0],-.66,p[1]),(0,a,0),s=max(1e-3,s)); hide(e,s<=0)
    for o,i,u_,v in CT: k=(f/70.+u_)%1; p=SEED[i]; put(o,(p[0]+.75*v[0]*k,-.8,p[1]+.75*v[2]*k),s=ss(k,0,.15)*(1-ss(k,.75,1))+1e-3)
