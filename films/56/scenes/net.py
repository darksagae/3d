# a field of neurons. 0-70: each fires alone, blue braking cells answer; 70-110: the brakes fall silent, the centre bursts; 110-220: all beat together, potassium gathers
exec(open(HERE+'/lib.py').read()); q=R3(11)
def neuron(p,s,col,seed,az,ax=None):
    r=R3(seed); m=F_(f'nn{seed}',col,bump=.25,nscale=5,coat=.3); P_=m.node_tree.nodes['Principled BSDF']; P_.inputs['Emission Color'].default_value=(*((1.,.24,.03) if col[2]<col[0]+.3 and col[0]>.4 else (.30,.60,1.)),1); P_.inputs['Emission Strength'].default_value=0
    inst(ball(m,4,(.62,.5,.66),b=.07,fr=3,seed=seed),p,s=s)
    def br(P0,d,L,R,dep):
        pts=[P0]
        for _ in range(4): d=d+r.normal(0,.22,3)*A_([1,.4,1]); d/=np.linalg.norm(d); pts.append(pts[-1]+d*L/4)
        Q=_PI(np.linspace(0,1,5),A_(pts))(np.linspace(0,1,34)); inst(tubedr(Q,np.linspace(R,R*.5,34),m,10))
        if dep: [br(pts[-1],d+r.normal(0,.55,3)*A_([1,.4,1]),L*.75,R*.5,dep-1) for _ in range(2)]
    for a in az: d=A_([math.cos(a),r.uniform(-.1,.35),math.sin(a)]); br(A_(p)+d*.42*s,d,1.15*s,.19*s,2)
    return P_
EX=[((0,0,.45),1.15)]+[((x,y,z),s) for x,y,z,s in ((-2.35,.6,3.35,.85),(2.2,.8,3.5,.85),(2.75,.4,.35,.8),(-2.75,.5,.2,.8),(-2.1,.6,-2.9,.85),(2.2,.6,-3.0,.85),(.1,1.0,-4.6,.8),(.05,1.2,5.0,.8))]; IN=[((-1.25,-.35,1.95),.50),((1.3,-.35,1.85),.50),((-1.3,-.35,-1.15),.50),((1.35,-.35,-1.2),.50)]
E_=[neuron(p,s,(.62,.60,.78),20+i,np.linspace(.3,6.1,6)[:5 if i else 6]+.4*i) for i,(p,s) in enumerate(EX)]; I_=[neuron(p,s,(.20,.40,.66),40+i,(.5+i,2.6+i,4.6+i)) for i,(p,s) in enumerate(IN)]
def arc(a,b,k): a,b=A_(a,float),A_(b,float); t=np.linspace(0,1,40)[:,None]; mid=(a+b)/2+A_([.5*k,-.5,.35*k]); return (1-t)**2*a+2*t*(1-t)*mid+t**2*b
am=F_('axm',(.60,.58,.74),bump=.15,coat=.3); im_=F_('axi',(.24,.44,.70),bump=.15,coat=.3); ce=EX[0][0]; AX=[]
for i,(p,s) in enumerate(EX[1:]): c=arc(ce,p,(-1)**i); inst(tubedr(c,np.linspace(.055,.04,40),am,8)); AX.append((c,0,i+1))
for j,(p,s) in enumerate(IN):
    c=arc(ce,p,1); inst(tubedr(c,.035,am,8)); near=np.argsort([np.linalg.norm(A_(p)-A_(e[0])) for e in EX[1:]])[:2]
    for n in near: inst(tubedr(arc(p,EX[1+n][0],-1),.035,im_,8))
sg=ball(glow('spk',(1.,.62,.20),2.2),2); SK=[inst(sg,s=.085) for _ in AX for _ in (0,1)]
kk=ball(glow('kio',(.62,.34,.92),.25),2,(.075,)*3); KI=[(inst(kk),i%9,q.uniform(0,6.28),q.uniform(.85,1.35),q.uniform(),q.uniform(0,6,2)) for i in range(120)]
view=std((.3,-14.6,.9),(0,.3,.25),fs=3.0)
def b1(f,t,n=14): u=(f-t)/n; return math.sin(np.pi*u)**1.2 if 0<u<1 else 0.
def frame(f):
    view((.3,-13.4-1.6*ss(f,60,130),.9),(0,.3,.25))
    syn=ss(f,104,132); Pn=22; bt=.5-.5*math.cos(2*np.pi*(f-96)/Pn)
    c=max(b1(f,10),b1(f,50)) if f<74 else ss(f,74,84)*(.35+.65*(.5-.5*math.cos(2*np.pi*(f-74)/Pn)))
    E_[0].inputs['Emission Strength'].default_value=.62*c
    for i,p in enumerate(E_[1:]): r=.8*max(b1(f,4+i*9),b1(f,48+((i*5)%7)*7)); k=ss(f,86+5*i,104+5*i); p.inputs['Emission Strength'].default_value=.55*(r*(1-k)+k*(.30+.70*bt))
    for i,p in enumerate(I_): p.inputs['Emission Strength'].default_value=1.0*max(b1(f,18+2*i,16),b1(f,58+2*i,16))*(1-ss(f,72,82))
    k=0
    for c,a,i in AX:
        for j in (0,1):
            o=SK[k]; k+=1; t0=84+3*i+j*11+Pn*max(0,math.floor((f-84-3*i-j*11)/Pn)); u=(f-t0)/16.; ok=0<=u<=1 and t0<212; put(o,c[int(np.clip(u,0,1)*39)]+A_([0,-.08,0]),s=.095*math.sin(np.pi*np.clip(u,0,1))**1.2+1e-4,hide=not ok)
    for o,i,a,R,u,h in KI: p,s=EX[i]; t=96+3*i+80*u; e=ss(f,t,t+20); put(o,A_(p)+A_([math.cos(a)*R*s*(.35+.65*e),-.35-.2*e,math.sin(a)*R*s*(.35+.65*e)])+.06*A_([math.sin(f*.06+h[0]),0,math.cos(f*.05+h[1])]),s=max(e,.01)**.5,hide=e<=.02)
