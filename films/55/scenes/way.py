# the road of pain in a see-through person. MODE two (loop 0-159): from the burned right arm, a fast light and a slow light; they cross in the cord and reach the left side of the brain
# MODE mind (loop 0-159): the brain close up: orange says where, violet says how much it matters | MODE home 0-199: morphine is swallowed, reaches cord and brain, and the light grows faint
# MODE sleep 0-199: propofol arrives (white), the busy brain becomes dim and slow
exec(open(HERE+'/lib.py').read()); exec(open(HERE+'/person.py').read()); MD=os.environ.get('MODE','two'); CLS=MD in('mind','sleep'); q=R3(4)
P=Person(C0=(0,-1.0,12.15) if not CLS else (0,-.9,15.35),k=.72 if not CLS else 1.75,alpha=.26 if not CLS else .14,lungs=not CLS,lung_alpha=.16,mouth=MD=='home'); W=P.T; K_=P.k
def P_(K,n=160): K=A_(K,float); t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(K,axis=0),axis=1))]; return CS(t/t[-1],K)(np.linspace(0,1,n))
IN_=[[-2.80,-.98,8.1],[-2.64,-.88,9.3],[-2.47,-.80,10.5],[-2.18,-.78,11.9],[-1.80,-.76,13.05],[-1.15,-.66,13.55],[-.45,-.54,13.68],[-.07,-.50,13.62]]
UPp=[[-.06,-.52,13.62],[.02,-.62,13.72],[.05,-.64,14.1],[.05,-.80,14.75],[.09,-.88,15.05],[.16,-.80,15.45],[.26,-.80,15.62],[.32,-.80,15.74]]
A1=P_(IN_); A2=P_(A_(IN_)+A_([.10,-.05,.02])*np.linspace(1,.15,8)[:,None]); U=P_(UPp); fm=F_('fast',(.95,.84,.48),coat=.4,bump=.1); sm_=F_('slow',(.92,.44,.14),coat=.4,bump=.1); um=F_('upm',(.72,.20,.34),coat=.4,bump=.1)
[inst(tubedr(W(Q),np.full(160,r),m,10)) for Q,r,m in ((A1,.036,fm),(A2,.020,sm_),(U,.028,um))]; R1,R2=np.vstack([A1,U]),np.vstack([A2,U])
f1=ball(glow('fl1',(1.,.88,.55),2.6),3); f2=ball(glow('fl2',(1.,.42,.10),2.2),3); SPK=[(inst(f1),R1,0),(inst(f2),R2,1),(inst(f2),R2,2)] if not CLS else []; bz=inst(ball(glow('brn',(1.,.16,.05),.8),3,(1,.45,1.5)),W([-2.80,-1.16,8.15]),s=.17) if not CLS else None
_bv=np.vstack([v for _,v,k,_ in P.BR if k not in('pons','med','mid')]); _lo,_hi=_bv.min(0),_bv.max(0); _pk=lambda y,z:(lambda c:c[np.argmax(c[:,0])])(_bv[(np.abs(_bv[:,1]-(_lo[1]+y*(_hi[1]-_lo[1])))<.08)&(np.abs(_bv[:,2]-(_lo[2]+z*(_hi[2]-_lo[2])))<.08)])   # point on the left surface; y 0 front..1 back, z 0 low..1 top
S1=_pk(.58,.86); LMB=[_pk(.42,.50),_pk(.12,.72),_pk(.16,.52)]
gd=lambda V,c,r:np.exp(-(np.linalg.norm(V-c,axis=1)/r)**2)[:,None]
mm=molecule('morphine',(.98,.80,.22),.050,r=.85,b=.32); MM=[]
if MD=='home':
    bvs=np.vstack([v for _,v,k,_ in P.BR if k not in('pons','med','mid')]); fr=bvs[(bvs[:,0]>0)|(bvs[:,1]<-1.2)]
    for i in range(34):
        t=[A_([.0+.10*q.normal(),-.75,13.1+1.1*q.uniform()]),fr[int(q.integers(len(fr)))]*1.0+A_([.03,-.05,0])][int(i%3>0)]; MM.append((inst(mm),P_([[0,-2.9,14.8],[0,-1.7,14.76],[0,-1.0,14.35],[0,-.85,13.2],[.25,-1.0,11.9],[.55,-1.25,11.1]],60),t,q.uniform(0,50),q.uniform(0,6,3)))
wh=ball(glow('ppf',(.95,.97,1.),.5),3); PF=[]
if MD=='sleep':
    bvs=np.vstack([v for _,v,k,_ in P.BR if k not in('pons','med','mid')]); fr=bvs[(bvs[:,0]>-.2)]; PF=[(inst(wh),fr[int(q.integers(len(fr)))],q.uniform(0,60),q.uniform(0,6)) for _ in range(46)]
world(col=(.24,.18,.18),k=.9,bg=(.026,.014,.018)); cyc.area('k',(9,-13,8),(0,0,0),5,2100,(1,.95,.88)); cyc.area('r',(-6,8,6),(0,0,0),5,1700,(.75,.84,1)); cyc.area('f',(-9,-11,-3),(0,0,0),8,800,(.9,.93,1)); c_=kit.camera(50); c_.data.dof.use_dof=False
def arr(f,t,h=14,d=40): return ss(f,t,t+h)*(1-ss(f,t+h,t+h+d))
def frame(f):
    if not CLS: a=.42+.05*math.sin(2*np.pi*f/160.); kit.look(c_,(13.2*math.sin(a),-13.2*math.cos(a),.8),(0,0,-.60),(0,0,1))
    else: a=.95+.07*math.sin(2*np.pi*f/(160. if MD=='mind' else 400)); kit.look(c_,(13.2*math.sin(a),-13.2*math.cos(a),1.2),(0,0,-.35),(0,0,1))
    dim=1-.85*ss(f,96,170) if MD=='home' else 1.
    for o,R,k in SPK:
        g=f%160 if MD=='two' else f; r_=0; u=0
        if MD=='two': u=(g-6)/(46. if k==0 else 146.) if k<2 else -1
        else: t0=((4,76,148),(4,150,300),(-90,60,140))[k]; dr=(46.,140.,140.)[k]; u=max([(g-t)/dr for t in t0 if 0<=(g-t)/dr<=1] or [-1])
        if 0<=u<=1:
            r_=(.085 if k==0 else .070)*min(1,14*u,14*(1-u)); 
            if MD=='home' and u>.5: r_*=max(dim,.30)
        i=np.clip(u,0,1)*319; j=int(i); put(o,W(R[min(j,319)]*(1-i+j)+R[min(j+1,319)]*(i-j))+A_([0,-.03,0]),s=max(r_,1e-3),hide=r_<.004)
    if MD=='two': g=f%160; b=.35+.65*max(arr(g,48,10,50),arr(g,138,12,20) if g>130 else 0); P.glow_brain(lambda V,k:gd(V,S1,.36)*A_([1.,.30,.04])*3.0*max(arr(g,46,10,40),arr(g,134,8,14)))
    elif MD=='home': b_=max(arr(f,46),arr(f,118)*dim,arr(f,190)*dim); P.glow_brain(lambda V,k:gd(V,S1,.36)*A_([1.,.30,.04])*3.0*b_)
    elif MD=='mind':
        w=2*np.pi*f/160; k1=.35+.65*(.5-.5*math.cos(w)); k2=.25+.75*(.5+.5*math.cos(w)); P.glow_brain(lambda V,k:gd(V,S1,.36)*A_([1.,.26,.03])*2.6*k1+sum(gd(V,l,.32) for l in LMB)*A_([.36,.08,1.])*1.7*k2)
    else:
        d_=ss(f,60,150)
        def act(V,k): n=np.sin(V[:,0]*4.1+f*.055)+np.sin(V[:,1]*3.3-f*.043+1)+np.sin(V[:,2]*4.6+f*.049+2); live=np.clip(n/2.2,0,1)**2; slow=.5+.5*np.sin(V[:,1]*1.6-f*.05); return live[:,None]*A_([1.,.42,.07])*1.8*(1-d_)+slow[:,None]*A_([.10,.18,.70])*.5*d_
        P.glow_brain(act)
    for o,K,t,d,h in MM:
        a=ss(f,d,d+46); e=ss(f,d+52,d+104); p=K[int(np.clip(a,0,1)*59)]+A_([.05*math.sin(h[0]),0,.05*math.cos(h[1])]); mid=A_([t[0]*.3+.15,-.95,(11.6+t[2])/2]); p=p*(1-e)+t*e+(mid-(K[-1]+t)/2)*math.sin(np.pi*e)*.8; put(o,W(p)+.015*A_([math.sin(f*.06+h[0]),0,math.cos(f*.05+h[1])]),h+f*.012,s=max(ss(f,d,d+6),.01),hide=f<=d)
    for o,t,d,h in PF: a=ss(f,20+d,76+d); g=1 if t[0]>0 else -1; p=A_([.12*g,-.78,14.0])*(1-a)+t*1.0*a+A_([.05*g,-.05,.02])*a; put(o,W(p),s=.045*ss(f,20+d,30+d)+1e-3,hide=f<=20+d)
