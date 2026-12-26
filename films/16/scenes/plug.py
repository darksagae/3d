# wound bed seen close. MODE=norm: von Willebrand factor uncoils on collagen (8-60), platelets stop, wake up and pile up (40-240). MODE=weak: the rope is short and thin, platelets pass by
exec(open(HERE+'/lib.py').read()); WK=os.environ.get('MODE')=='weak'; r=R3(11); ZF=-1.75; GX=2.35
# floor: collagen, on both sides the last lining cells
bed=vmat('bed',rough=.6,bump=.4,ns=6,coat=.05); X=np.linspace(-6.5,6.5,300); Y=np.linspace(-1.3,4,90); Xg,Yg=np.meshgrid(X,Y,indexing='ij'); H=ZF-.10+.06*np.sin(Xg*1.7)+.05*np.sin(Yg*2+Xg); P2=np.column_stack([Xg.ravel(),Yg.ravel()]); c=A_([.74,.50,.40])*(1+.12*nz(P2,3,2))[:,None]; cmesh('bed',np.column_stack([P2,H.ravel()]),grid(300,90)[:,::-1],np.clip(c,0,1),bed)
Z=np.linspace(0,1,60); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); T=ZF-.10+.06*np.sin(Xg*1.7)+.05*np.sin(-2.6+Xg); zz=T+(-7.5-T)*Zg; P3=np.column_stack([Xg.ravel(),zz.ravel()]); c=A_([.66,.42,.35])*(1+.10*nz(P3*[.6,2.2],2.5,4)+.06*np.sin(P3[:,1]*13+1.5*nz(P3,.8,3)))[:,None]; cmesh('bf',np.column_stack([Xg.ravel(),np.full(Xg.size,-1.3),zz.ravel()]),grid(300,60),np.clip(c,0,1),bed)
q_=R3(3)
for i in range(46): t=np.linspace(-GX-1.2,GX+1.2,40); y=q_.uniform(-1.32,2.6); s_=q_.uniform(-.25,.25); tube(np.column_stack([t,y+s_*t*.4+.10*np.sin(t*1.5+i),ZF-.03+.07*np.sin(t*q_.uniform(1.2,2.4)+i)+q_.uniform(-.03,.06)]),q_.uniform(.035,.075),F_('co',(.93,.80,.68),rough=.5,nscale=5,mottled=.15,coat=.15),8)
en=F_('en',(.84,.42,.36),bump=.3,nscale=4,coat=.25); nu_=F_('enu',(.42,.17,.38),bump=.3); v,f_=ico(5)
for sg in (-1,1):
    for j in range(3):
        for i in range(2): x=sg*(GX+1.25+i*2.35)+.2*(j%2); inst(data(np.sign(v)*np.abs(v)**.8*A_([1.22,1.10,.13])*(1+.04*nz(v,3,i+j*2+5))[:,None],f_,en),(x,-.35+j*2.1,ZF+.10)); inst(ball(nu_,3,(.38,.34,.13)),(x,-.75+j*2.1,ZF+.22))
# the rope: beads that lie coiled and are pulled out by the stream
gm=F_('vwf',(.20,.62,.50),bump=.25,nscale=8,coat=.3); bd=ball(gm,2,b=.05); VW=[]; NB=9 if WK else 26
for i in range(3 if WK else 8): x0=(-1.9,-.6,.6)[i] if WK else -2.15+.44*i+.1*(i%2); y0=(-1.0,-.55,-1.1)[i%3]+.12*(i//3); qq=R3(20+i); a=qq.normal(0,1,(NB,3)); a=a/np.linalg.norm(a,axis=1)[:,None]*.20*qq.uniform(.5,1,(NB,1)); VW.append((x0,y0,a,qq.uniform(0,6),6+i*5,[inst(bd,s=.062 if WK else .075) for _ in range(NB)]))
# stream above
RM=rbcd(.40); RB=[(inst(RM),r.uniform(-7.5,7.5),r.uniform(-.6,2.8),r.uniform(1.55,6.0),r.uniform(0,6,3),r.uniform(.8,1.1)) for _ in range(54)]
# platelets: places in a mound, filled from below
TG=[]; rad=.40
for lay in range(6):
    w=2.05-.36*lay; z=ZF+.30+lay*.42; n=int(2*w/.62)+1
    for y in (-.95,-.35): TG+=[(x+(.3 if (lay+(y>-.5))%2 else 0)+r.uniform(-.07,.07),y+r.uniform(-.06,.06)+.10*lay,z+r.uniform(-.05,.05)) for x in np.linspace(-w,w,n) if abs(x)<w+.1]
TG=sorted(TG,key=lambda p:p[2]*1.4+abs(p[0])*.25+r.uniform(0,.25)); 
if WK: TG=[TG[0],TG[3]]
S=[]
for i,p in enumerate(TG): t1=(70+i*60 if WK else 54+i*(160./len(TG))); S.append((Plt(i,.30),A_(p),t1,r.uniform(0,6,3),r.uniform(.6,1.5)))
PS=[(Plt(100+i,.30),r.uniform(0,16),r.uniform(-1.05,.4),r.uniform(ZF+.55,1.7) if not WK else r.uniform(ZF+.45,1.3),r.uniform(0,6,3)) for i in range(26 if WK else 9)]
dA=ball(glow('adp',(1.,.66,.16),.45),2); dT=ball(glow('txa',(.95,.30,.36),.40),2); GR=[(inst(dA if i%2 else dT),i,r.normal(0,1,3),r.uniform(0,40)) for i in range(0 if WK else 150)]
fog(3.4,.45); view=std((.7,-12,1.9),(0,0,.1),fs=1.5)
def frame(f):
    for o,x,y,z,rt,sp in RB: X_=-7.5+(x+7.5+f*.085*sp)%15; put(o,(X_,y,z+.12*math.sin(X_+rt[0])),rt+X_*.4)
    for x0,y0,a,ph,t0,O in VW:
        k=ss(f,t0+8,t0+46); dn=ss(f,t0-8,t0+10); L_=(.8 if WK else 2.7)*k
        for j,o in enumerate(O): u=j/(len(O)-1.); ext=A_([u*L_,.08*math.sin(u*9+ph+f*.05),.13+.26*math.sin(np.pi*min(1,u*1.3))*(1+.12*math.sin(f*.11+u*6+ph))+.05*math.sin(u*14+ph)]); p=A_([x0,y0,ZF+.16])+(a[j]+A_([.0,0,.12]))*(1-k)+ext*k+A_([-1.6*(1-dn),0,2.2*(1-dn)]); put(o,p,hide=dn<.001 and f<t0-8)
    for i,(P,p,t1,rt,h) in enumerate(S):   # fly in, touch, roll, stop, wake up
        d=f-(t1-44); a=A_([-6.4-(.0),p[1],p[2]+1.3+h]); m=A_([p[0]-1.5,p[1],p[2]+.20])
        if d<0: P.set(a,hide=True); continue
        if d<30: u=d/30.; q=a*(1-u)+m*u; q[2]=a[2]+(m[2]-a[2])*ST(u); ro=rt*(1-u)+A_([0,f*.09,0])
        else: u=min(1,(d-30)/22.); q=m+(p-m)*(1-(1-u)**2); ro=A_([0,0,0])+A_([0,(t1-14)*.09+ (1-(1-u)**2)*1.6,0])+rt*0
        P.set(q,ro,k=ST(np.clip((d-46)/22.,0,1)),hide=False)
    for P,x0,y,z,rt in PS:
        X_=-7.5+(x0+f*.078)%16; zz=z
        if not WK: zz=max(z,ZF+.9+2.6*ss(f,60,200)*math.exp(-(X_/2.2)**2))
        P.set((X_,y,zz),rt+X_*.7,hide=X_>7.4)
    for o,i,v,t in GR:
        s_=S[i%len(S)]; d=f-(s_[2]+12+t); 
        if d<0: put(o,hide=True); continue
        h=(d%52)/52.; q=s_[1]+v*A_([.9,.5,.55])*h*1.6+A_([2.2*h*h,-.35,1.5*h]); put(o,q,s=.060*min(1,h*8)*min(1,(1-h)*5)+1e-3,hide=False)
