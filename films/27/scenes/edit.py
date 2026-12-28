# the editor (violet) slides along the DNA until its guide (green) matches; the strands open; one wrong letter (red) is changed into the right one (gold); the editor falls apart. 0..220
r=R3(4); view=std((.6,-11.8,1.3),(0,0,.1),fs=2.2); N=60; DX=.215; XB=(np.arange(N)-N/2+.5)*DX; TW=2*np.pi/10.5; RR=.90; PH=2.35; K=33
ma=F_('sa',(.20,.40,.68),rough=.38,bump=.15,coat=.35); mb=F_('sb',(.40,.52,.66),rough=.38,bump=.15,coat=.35); BC=[F_('b%d'%i,c,rough=.4,bump=.12,coat=.25) for i,c in enumerate(((.62,.44,.40),(.44,.56,.50),(.66,.60,.46),(.48,.44,.60)))]; hb=[tubed([[0,0,0],[0,0,.5],[0,0,1]],.075,m,10) for m in BC]; seq=r.integers(0,4,N)
bad=tubed([[0,0,0],[0,0,.5],[0,0,1]],.105,glow('bad',(1.,.14,.08),1.3),12); good=tubed([[0,0,0],[0,0,.5],[0,0,1]],.105,glow('good',(1.,.74,.18),1.1),12); A=[inst(hb[s]) for s in seq]; B=[inst(hb[s^1]) for s in seq]; XBd,XG=inst(bad),inst(good)
edm=F_('edi',(.56,.34,.78),bump=.3,coat=.4); body=blob(edm,24,.95,8,sp=.62,l=4); arm_=blob(F_('dea',(.90,.40,.56),bump=.25,coat=.4),8,.36,9,sp=.6,l=4); E=inst(body); AR_=inst(arm_); gd=glow('gui',(.30,.92,.42),.8); TB=[]; sp=ball(glow('spk',(1.,.85,.45),1.6),2); SP=[(inst(sp),r.uniform(0,6.28),r.uniform()) for _ in range(20)]
FG=[(inst(ball(edm if i%3 else F_('dea'),3,b=.15,seed=i%5)),r.normal(0,1,3),r.uniform(.14,.30),r.uniform(0,6,3)) for i in range(26)]
for i in range(16): t=np.linspace(-1,1,70); x0,z0=r.uniform(-3,3),r.uniform(-6,6); tube(np.column_stack([x0+4*t+.4*np.sin(t*5+i),3.4+r.uniform(0,2)+.3*np.cos(t*6+i),z0+.7*np.sin(t*3+i)]),r.uniform(.07,.13),F_('chr%d'%(i%2),((.30,.18,.40),(.36,.24,.46))[i%2],bump=.3),8)
def rod(o,p,q,s=1.,h=False): d=q-p; put(o,p,A_(Vector(d).to_track_quat('Z','Y').to_euler()),(s,s,max(1e-3,np.linalg.norm(d))),hide=h)
def frame(f):
    for o in TB: bpy.data.objects.remove(o)
    TB.clear(); xe=-6.6+(XB[K]+6.6)*(ss(f,0,38)*.52+ss(f,44,76)*.48); op=ss(f,80,104)*(1-ss(f,150,174)); go=ss(f,172,214); ph=.10*math.sin(f*.03)+PH0; W=lambda x:op*np.exp(-((x-XB[K])/.75)**4)
    def S(x,k): a=x/DX*TW+ph+(0 if k==0 else PH); w=W(x); y,z=RR*np.cos(a),RR*np.sin(a); zt=(1.02 if k==0 else -1.02); return np.stack([x,y*(1-w)-.55*w,z*(1-w)+zt*w],-1)
    xs=np.linspace(XB[0]-.6,XB[-1]+.6,420); TB.append(tube(S(xs,0),.135,ma,12)); TB.append(tube(S(xs,1),.135,mb,12)); fx=ss(f,118,132)
    for i,x in enumerate(XB):
        a,b=S(x,0),S(x,1); w=float(W(x)); mid=(a+b)/2; ea=a+(mid-a)*(1-w)+A_([0,0,-.62])*w; eb=b+(mid-b)*(1-w)+A_([0,0,.62])*w; rod(B[i],b,eb)
        if i!=K: rod(A[i],a,ea)
        else: A[i].hide_render=True; rod(XBd,a,ea,1-.9*fx,fx>=.98); rod(XG,a,ea,.1+.9*fx+.25*math.sin(np.pi*ss(f,130,160)),fx<=.02)
    p=A_([xe,1.45,-.10]); wob=A_([0,.05*math.sin(f*.12),.05*math.sin(f*.09)]); k=1-ss(f,172,186); put(E,p+wob,(.05*math.sin(f*.07),0,0),s=max(1e-3,k*1.0),hide=k<=0); 
    q=A_([xe+.15,.35,1.72])+(A_([XB[K]+.05,-.62,1.55])-A_([xe+.15,.35,1.72]))*ss(f,102,118)*(1-ss(f,136,152)); put(AR_,q+wob,(0,.2*math.sin(f*.08),0),s=max(1e-3,k*1.0),hide=k<=0)
    # guide: a green strand on the editor that pairs with the lower strand once the DNA is open
    if k>0: m=ss(f,96,112)*(1-ss(f,146,160)); u=np.linspace(-1,1,30); G0=np.column_stack([xe+.62*u,-.15-.25*np.cos(u*1.6),-1.05-.18*np.sin(u*4)]); G1=np.column_stack([XB[K]+.80*u,-.70+0*u,-.36+.05*np.sin(u*6)]); TB.append(inst(tubed(G0*(1-m)+G1*m,.075*k,gd,9)))
    for o,a,u in SP: t=ss(f,116+8*u,140+8*u); c=S(XB[K],0)+A_([0,-.1,-.3]); put(o,c+A_([math.cos(a),-.3,math.sin(a)])*(.12+.75*t),s=.05*math.sin(np.pi*t)+1e-3,hide=t<=0 or t>=1)
    for o,d,s,rt in FG: put(o,A_([XB[K],.45,.2])+d*A_([.55,.25,.55])*(1+1.6*go)+A_([0,-.3*go,-.5*go]),rt+f*.012,s=s*ss(f,172,184)*(1-ss(f,192,216))+1e-3,hide=f<=172 or f>=216)
PH0=-(XB[K]/DX*TW)+math.pi*.5
