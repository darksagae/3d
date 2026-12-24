# low oxygen calls a new vessel: a tip cell leads each sprout up the VEGF trail, two sprouts meet, and blood runs through the loop. 0..220
r=R3(6); collagen(110,(-8,8),(1.5,5),(-6.5,6.5),4,r=(.014,.034)); view=std((.6,-13.2,1.4),(0,0,.1)); mi=F_('ti',(.80,.30,.24),bump=.3,nscale=4); mo=F_('to',(.74,.42,.34),bump=.35,nscale=4); nk=F_('nue',(.36,.13,.30),bump=.3)
ZP=-3.0; TV=Tube(x=(-8,8),z=ZP,n=20,Rc=.30,sp=2.0,q=.85,wall=.13,m=mi,m2=mo); T_=20.
def arc(sg,n=90):   # path of one sprout from the parent to the top of the loop
    a=np.linspace(0,np.pi/2,900); P=np.column_stack([sg*1.95*np.cos(a)**.5,0*a,ZP+.86+4.75*np.sin(a)**.95]); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; q=np.linspace(0,d[-1],n); return np.column_stack([np.interp(q,d,P[:,k]) for k in range(3)])
PA={sg:arc(sg) for sg in (-1,1)}; LP=np.vstack([PA[-1],PA[1][::-1][1:]]); dl=np.r_[0,np.cumsum(np.linalg.norm(np.diff(LP,axis=0),axis=1))]; LL=dl[-1]
def onloop(s): return A_([np.interp(s,dl,LP[:,k]) for k in range(3)])
th=np.linspace(-.12*np.pi,1.12*np.pi,34)
def half(P,R,w=.10):   # vessel opened towards the camera: inner and outer sheet plus the two cut rims
    T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; N=np.column_stack([-T[:,2],0*T[:,0],T[:,0]]); n=len(P)
    def sh(q): return (P[:,None]+q[:,None,None]*(np.cos(th)[None,:,None]*N[:,None]+np.sin(th)[None,:,None]*A_([0,1,0])[None,None])).reshape(-1,3)
    A,B=sh(R),sh(R+w); g=grid(n,34); a=A.reshape(n,34,3); b=B.reshape(n,34,3); return (A,g),(B,g[:,::-1]),(np.stack([a[:,0],b[:,0]],1).reshape(-1,3),grid(n,2)),(np.stack([a[:,-1],b[:,-1]],1).reshape(-1,3),grid(n,2)[:,::-1])
OB=[]; vg=ball(glow('vegf',(.25,.85,.55),1.1),2); SG=[(inst(vg),r.uniform(-2.4,2.4),r.uniform(-1.2,.6),r.uniform(),r.uniform(0,6)) for _ in range(150)]
tipm=F_('tip',(.86,.46,.36),bump=.35,nscale=5); fil=F_('fil',(.90,.60,.48),coat=.2); BN=ball(nk,3,(.26,.12,.13))
NU=[(inst(BN),u,sd,k) for k in (-1,1) for u,sd in ((.10,1),(.24,-1),(.38,1),(.52,-1),(.66,1),(.80,-1))]; NP_=[inst(BN,(x,-.10,ZP+s*(.99)),(0,0,0)) for x,s in ((-3.2,1),(-.1,1),(3.1,1),(-1.6,-1),(1.7,-1))]
hyp=[Cell(.62,40+i,mem=F_('hm',(.52,.42,.56)),cyt=F_('hc',(.66,.55,.68),rough=.55),nuc=((0,0,.42,.40,0),),l=4,squash=(1.25,1,.9)) for i in range(4)]; HP=((-2.5,4.35),(-.8,4.75),(1.0,4.7),(2.6,4.3))
me=rbcd(.24); RB=[(inst(me),i,r.uniform(0,6,3),r.uniform(0,2*np.pi),r.uniform()**.5) for i in range(34)]
def frame(f):
    for o in OB: bpy.data.objects.remove(o)
    OB.clear(); TV.set(lambda x:.85+.03*np.sin(x*1.3)+.10*(np.exp(-((np.abs(x)-1.95)/.6)**2))*ss(f,14,50),f,T=T_)
    g=ss(f,22,128)*1.0; op=ss(f,118,160); R0=.17+.17*ss(f,60,150)
    for sg in (-1,1):
        P=PA[sg]; k=max(4,int(round(g*89)))+1 if g>.02 else 0
        if not k: continue
        Q=P[:k].copy(); e=g*89; 
        if k<90 and e<89: Q[-1]=P[k-2]+(P[k-1]-P[k-2])*min(1,max(.05,e-(k-2)))
        s=np.arange(len(Q)); left=(len(Q)-1-s)/10.; tap=np.clip(left+.25,.0,1)**.6 if op<=0 else np.maximum(np.clip(left+.25,0,1)**.6,op); base=1+.9*np.exp(-s/4.); R=R0*tap*base
        if len(Q)>3:
            for (V,F),m in zip(half(Q,np.maximum(R,.02)),(mi,mo,mo,mo)): OB.append(obj(V,F,m))
        if op<1:   # the leading cell and its fingers
            tp=Q[-1]; d=(Q[-1]-Q[-2]); d=d/(np.linalg.norm(d)+1e-9); t=np.linspace(-1,1,26); q=1-op; OB.append(inst(tubedr(tp[None]+d[None]*(t*.52)[:,None],(.02+.26*(1-t**2)**.8)*q+.001,tipm,14))); OB.append(inst(BN,tp+A_([0,-.20,0])-d*.08,(0,-math.atan2(d[2],d[0]),0),q))
            for j in range(9):
                a=(j-4)*.27+.10*math.sin(f*.13+j*2); c_,s_=math.cos(a),math.sin(a); dd=A_([d[0]*c_-d[2]*s_,.25*math.sin(j*2.1),d[0]*s_+d[2]*c_]); ln=(.55+.30*math.sin(f*.11+j*1.7))*q; u=np.linspace(0,1,8)[:,None]; st=tp+d*.38*q; OB.append(tube(st+dd*u*ln+A_([0,0,.05*math.sin(f*.2+j)])*u**2,.020*q+.001,fil,5))
    for o,u,sd,k in NU:
        P=PA[k]; i=int(u*88); v=ss(g,u+.02,u+.14); T=P[i+1]-P[i]; T/=np.linalg.norm(T); N=A_([-T[2],0,T[0]]); put(o,P[i]+N*sd*(R0+.16)+A_([0,-.02,0]),(0,-math.atan2(T[2],T[0]),0),s=max(v,1e-3),hide=v<=0)
    for o,x,y,u,p in SG: k=(f/88.+u)%1; fade=1-.82*ss(f,150,205); put(o,(x*(1-.25*k)+.12*math.sin(f*.06+p),y,4.6-6.4*k),s=.052*min(1,8*k,5*(1-k))*fade+1e-3)
    for c,(x,z) in zip(hyp,HP): c.at((x,-.2+.05*math.sin(f*.05+x),z))
    for o,i,rt,a,q in RB:   # blood enters the left leg and returns by the right one
        t=f-132-i*0; s=(i*LL/34.+max(0,f-128)*.105)%LL if f>=128 else -1; front=max(0,f-128)*.16; ok=f>=128 and s<front; p=onloop(max(s,0)); rad=max(0,R0-.23)*q; put(o,p+A_([rad*math.cos(a),.05+abs(rad*math.sin(a)),0]),rt+f*.05+s,hide=not ok)
