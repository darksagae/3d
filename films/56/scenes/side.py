# a see-through person after a seizure, seen first from the side: on his back the tongue falls back and saliva pools in the throat (0-50).
# The camera rises, he is rolled on his side, head tilted back (56-108): the tongue falls forward, saliva runs out of the mouth (110-170), he breathes. 0-220
exec(open(HERE+'/lib.py').read()); exec(open(HERE+'/person.py').read()); P=Person(C0=(0,-1.0,13.6),alpha=.42); W=P.T; q=R3(3)
fl=F_('mat_',(.085,.07,.105),rough=.85,bump=.12,nscale=2,coat=0); BZ=-1.42; X_,Y_=np.meshgrid(np.linspace(-16,16,60),np.linspace(-16,16,60),indexing='ij'); bed=obj(np.stack([X_,Y_,0*X_+BZ],-1).reshape(-1,3),grid(60,60),fl)
cu=inst(ball(F_('cush',(.34,.44,.52),bump=.3,nscale=5,coat=.05),4,(1.15,1.35,.32),b=.04,fr=2),(0,0,0)); 
sm_=see('sal',(.86,.92,.90),.75,rough=.06,coat=1.); sb=ball(sm_,3); SA=[(inst(sb),q.uniform(),q.normal(0,1,3),q.uniform(.045,.085)) for _ in range(44)]
mk=ball(see('air2',(.62,.86,1.),.60,rough=.15,coat=.5),2); AIR=[]; bv=P.LG[[k for _,_,k in P.LG].index('bro')][1]
for p in bv[q.integers(0,len(bv),70)]/100.: g=1 if p[0]>0 else -1; K=np.vstack([[.0+.35*q.normal(),-2.5-.7*q.uniform(),14.95+.35*q.normal()],P.air[::12],[[0,-.98,13.7],[0,-.96,13.15],[g*.24,-.92,12.88],[(g*.24+p[0])/2,(p[1]-.92)/2,(12.88+p[2])/2],p]]); AIR.append((inst(mk,s=.030),K,q.uniform()))
world(col=(.24,.18,.18),k=.9,bg=(.026,.014,.018)); cyc.area('k',(-5,-9,12),(0,0,0),6,2300,(1,.95,.88)); cyc.area('f',(8,-8,7),(0,0,0),8,1000,(.9,.93,1)); cyc.area('r',(3,10,7),(0,0,0),5,1200,(.75,.84,1)); c_=kit.camera(50); c_.data.dof.use_dof=False
# body axes in the world when he lies on his back: head to the left (-x), front up (+z); the camera is on his left side
B0=A_([[0,0,-1],[-1,0,0],[0,-1,0]],float); rx=lambda a:A_([[1,0,0],[0,math.cos(a),-math.sin(a)],[0,math.sin(a),math.cos(a)]])
MOU=A_([0,-1.93,14.76]); PM=P.mouthP
def frame(f):
    u=ss(f,56,108); cam=ss(f,40,96); R=rx(-u*math.radians(82))@B0; tilt=.30*ss(f,70,112)*1.0; T=A_([.35,0,.16*math.sin(np.pi*u)+.10*u]); w_=lambda p:(R@W(p).T).T+T if np.ndim(p)>1 else R@W(p)+T
    P.e.matrix_world=Matrix([[*R[0],T[0]],[*R[1],T[1]],[*R[2],T[2]],[0,0,0,1]]); v=.10*max(0,math.sin(f*.20))*(1-u) if f<104 else .95*max(0,math.sin(2*np.pi*(f-108)/56.))**1.2*ss(f,108,122); P.set(tilt,v); P.tong(1-ss(f,64,112),-.05*u,tilt)
    el=math.radians(8+74*cam); D=13.2-1.6*ss(f,0,40); kit.look(c_,(-.9,-D*math.cos(el),D*math.sin(el)),(-.35,.15*cam,-.45-.1*cam),(0,0,1)); hd=w_(P.bend(A_([0,-.80,15.75]),tilt)); put(cu,(hd[0],hd[1]+.05,BZ+.10),(0,0,.5*u))
    for i,(o,a,n,s_) in enumerate(SA):   # saliva: pooled at the back of the throat; then along the cheek, out of the mouth, onto the floor
        k0=int((.52+.36*a)*149); j=.055*n; pool=PM[k0]+A_([j[0],.09+.3*abs(j[1]),j[2]]); t0=104+46*(1-a)+3*(i%4); e=ss(f,t0-16,t0+18); k=int(np.clip((.52+.36*a)*(1-e),0,1)*149); side=PM[k]+A_([-.09*u,.09*(1-u),0])+j*A_([.6,.8,.8]); ps=w_(P.bend(side if f>=60 else pool*(1-ss(f,30,60))+side*ss(f,30,60),tilt)); m=w_(P.bend(MOU,tilt)); fa=float(np.clip((f-t0-18)/26.,0,1)); gd=A_([m[0]+.05+.34*n[0]*.6,m[1]+.24+.22*abs(n[1])+.10*n[2]*.5,BZ+.03]); 
        if fa>0: p=ps*(1-ss(fa,0,.35))+m*ss(fa,0,.35); p=p*(1-ss(fa,.3,1))+gd*ss(fa,.3,1); p[2]=p[2]
        else: p=ps
        fl_=ss(fa,.8,1); put(o,p,s=(s_*(1+1.5*fl_),s_*(1+1.5*fl_),s_*(1-.6*fl_)))
    for i,(o,K,a) in enumerate(AIR): s=float(np.clip(v*1.4-.40*a,0,1)); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(K,axis=0),axis=1))]; put(o,w_(P.bend(_PI(d/d[-1],K)(s),tilt))+.018*A_([math.sin(f*.1+i),math.cos(f*.08+i),math.cos(f*.11+i)]))
