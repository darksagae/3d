# urate needles in the joint fluid. A neutrophil tries to swallow a sheaf, cannot, sounds the alarm (interleukin one), breaks open, and many others come. 0..220
exec(open(HERE+'/lib.py').read()); r=R3(5); C0=A_([-.15,0,.95]); R=1.45
ur=F_('ura',(.98,.96,.88),rough=.15,bump=.05,mottled=.05,coat=.9); t_=np.linspace(-1,1,13); nd=tubedr(np.column_stack([0*t_,0*t_,t_]),.032*np.clip(1-np.abs(t_)**4,.03,1),ur,6)
NM=neutrophil(R,60); NNC=[q.mean(0) for _,q in NM.nuc]
SH=[(A_([r.normal(0,.20),-.42*R-.10+r.uniform(-.08,.05),r.normal(0,.20)-.30]),r.normal(.55,.42),r.uniform(.85,1.75)) for _ in range(22)]; SN=[inst(nd) for _ in SH]
FN=[]
for x,z in pack(64,lambda x,z:np.hypot(x+.15,z-.95)>1.9,(-3.7,3.7),(-5.6,5.6),.62,3): FN.append((inst(nd),A_([x,r.uniform(-.4,2.2),z]),A_([r.normal(0,.5),r.uniform(0,3.14),0]),r.uniform(.45,1.15),r.uniform(0,6.28)))
il=beads([[0,0,0],[.06,0,.03],[-.05,.02,.05]],[.06,.05,.05],glow('il1',(1.,.34,.12),.8),l=2); IL=[(inst(il),r.uniform(0,2*np.pi),r.uniform(),r.normal(0,1,3)) for _ in range(120)]
gr=ball(F_('ng',(.70,.36,.46),coat=.3),2); GR=[(inst(gr),r.uniform(0,2*np.pi),r.uniform(0,1)**.5,r.uniform(.4,1.6),r.normal(0,1)) for _ in range(90)]; pcs=[ball(F_('nm'),3,(1,.45,.7),b=.12,seed=k) for k in range(4)]; PC=[(inst(pcs[k%4]),2*np.pi*k/18+.1,r.uniform(.14,.30),r.uniform(.7,1.5)) for k in range(18)]
OT=[(neutrophil(.74,70+i,l=4),A_(p),t) for i,(p,t) in enumerate((((-2.45,-.1,3.5),112),((2.2,.1,3.45),120),((-2.5,.0,-1.65),128),((2.35,-.1,-1.25),136),((.05,.2,4.35),146),((-.1,-.2,-2.75),152)))]
collagen(22,(-8,8),(3.0,5.4),(-6.4,6.4),4,col=(.80,.70,.52))
view=std((.4,-13.0,1.1),(0,0,.0))
def frame(f):
    a=2*np.pi*f/120; k=ss(f,0,34); e_=ss(f,34,66); al=ss(f,70,100); br=ss(f,112,140); p=C0+A_([-4.4*(1-k),0,.8*(1-k)])+.035*A_([math.sin(a),0,math.cos(a)])+al*(1-br)*.03*A_([math.sin(f*1.9),0,math.cos(f*2.3)]); sw=1+.12*al*(1-br)
    def fn(V): n=V/np.linalg.norm(V,axis=1)[:,None]; arm=.34*math.sin(np.pi*min(1,ss(f,20,70)))*np.exp(-((n[:,0]-.75)**2+(n[:,2]+.3)**2)/.25); return V*(sw*(1+arm)*(1-.55*br)*(1+.22*al*np.maximum(0,np.sin(n[:,0]*7+1)*np.sin(n[:,2]*8)))) [:,None]
    NM.at(p,(0,.08*math.sin(a),0),sc=max(1-ss(f,126,146),.001)); NM.deform(fn); hide(NM.e,f>=146)
    s0=C0+A_([2.05,0,-.35]); inn=C0+A_([.05,0,-.42]); c_=s0*(1-e_)+inn*e_
    for o,(d,th,L) in zip(SN,SH): put(o,c_+d+A_([.12*math.sin(a+th)*(1-e_),0,.04*math.cos(a)]),(0,th+.06*math.sin(a),0),s=(1,1,L*.5*1.55))
    for o,b,rt,L,ph in FN: put(o,b+.16*A_([math.sin(f*.025+ph),0,math.cos(f*.022+ph)]),rt+A_([0,.10*math.sin(f*.03+ph),0]),s=(1,1,L*.62))
    for o,an,u,v in IL: g=(f-76-60*u)/70.; q=min(max(g,0),1); n=A_([math.cos(an),0,math.sin(an)]); put(o,C0+n*(.95+3.4*q**.8)*A_([1,1,1.15])+A_([.3*v[0]*q,-.55+.2*v[1],.3*v[2]*q]),v+f*.03,s=min(1,8*q)*(1-ss(q,.75,1))*1.1+1e-4,hide=g<=0 or g>=1)
    for o,an,rr,d,v in GR: q=ss(f,122,200); n=A_([math.cos(an),0,math.sin(an)]); put(o,C0+n*(R*.85*rr+d*1.5*q)+A_([0,-.45+.2*v,-.1*q]),s=.055*ss(f,118,130)*(1-.5*q)+1e-4,hide=f<118)
    for o,an,s_,d in PC: q=ss(f,122,205); n=A_([math.cos(an),0,math.sin(an)]); put(o,C0+n*(R*.92*(1-.0)+d*.9*q)+A_([0,-.25,-.15*q]),(0,an+q*d,0),s=s_*ss(f,120,132)*(1-.35*q)+1e-4,hide=f<120)
    for i,(c,b,t) in enumerate(OT): q=ss(f,t-30,t+34); st=b*A_([2.4,1,1.9]) if abs(b[0])>.5 else b*A_([1,1,2.9]); c.at(st*(1-q)+b*q+.04*A_([math.sin(a+i),0,math.cos(a+i)]),(0,2.2*(1-q)+.1*math.sin(a+i),0)); w=(1-q)*.14; c.deform(lambda V:V*A_([1+w*math.sin(f*.2+i),1,1-w*math.sin(f*.2+i)]))
