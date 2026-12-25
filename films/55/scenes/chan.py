# one channel in the wall of a nerve cell. MODE trpv 0-179: heat opens TRPV1, sodium and calcium rush in
# MODE lido 0-219: a sodium channel works; lidocaine slips through the membrane and plugs it from the inside | MODE ket 0-219: glutamate opens the NMDA receptor; ketamine falls into the pore and plugs it
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','trpv'); q=R3(5); TZ=dict(trpv=.75,lido=.75,ket=.10)[MD]
Bil(x=(-4.0,4.05),top=TZ,th=1.5,hole=lambda x,y:np.hypot(x,y+.1)<1.12)
c1,c2=dict(trpv=((.74,.20,.16),(.88,.34,.22)),lido=((.80,.44,.14),(.90,.56,.22)),ket=((.30,.40,.72),(.42,.56,.82)))[MD]; m1,m2=F_('nc1',c1,coat=.35),F_('nc2',c2,coat=.35); mg=[see('ng1',c1,.42),see('ng2',c2,.42)]; Z0=TZ-.75
E_=empty((0,-.35,Z0)); H_=[]
for sx,sy,m in ((-1,-1,mg[0]),(1,-1,mg[1]),(-1,1,m2),(1,1,m1)):
    P=[[.34*sx,.24*sy,1.05],[.46*sx,.20*sy,.70],[.40*sx,.22*sy,.32],[.42*sx,.24*sy,-.06],[.38*sx,.22*sy,-.44],[.30*sx,.20*sy,-.80],[.62*sx,.10*sy,.15],[.64*sx,.12*sy,-.35],[.60*sx,.08*sy,.55]]; R=[.30,.33,.33,.33,.32,.30,.27,.27,.25]
    if MD=='trpv': P+=[[.66*sx,.2*sy,-1.15],[.92*sx,.22*sy,-1.45],[.74*sx,.1*sy,-1.80]]; R+=[.30,.32,.30]   # large part inside the cell
    H_.append((inst(beads(P,R,m),par=E_),sx,sy))
def opn(k): [put(o,((-.14+.24*k)*sx if sy<0 else (-.10+.18*k)*sx,(.08*k)*sy,0),(0,.10*k*sx,0)) for o,sx,sy in H_]
CL_=[]
if MD=='ket':   # four clamshells on top, glutamate sits in the clefts
    for i,(x,y) in enumerate(((-.78,-.30),(.78,-.30),(-.62,.55),(.62,.55))):
        g=1 if x>0 else -1; e=empty((x,y-.1,Z0+1.55)); m=(m1,m2)[i%2]; lo=inst(beads([[0,0,0],[.12*g,.02,.25],[-.10*g,.05,.12]],[.40,.34,.30],m),par=e); up=inst(beads([[.05*g,0,.92],[.14*g,.04,1.22],[-.08*g,.03,1.12],[.36*g,.05,.62]],[.38,.36,.32,.24],m),par=e); inst(beads([[.1*g,.1,1.60],[.0,.12,1.95],[.12*g,.1,2.25]],[.36,.40,.34],m),par=e); CL_.append((e,up,g,x))
NAm=ball(glow('nai',(.98,.84,.12),.25),3,(.12,)*3); CAm=ball(glow('cai',(.30,.80,1.),.8),3,(.14,)*3); KA=(lambda i:i%3==1) if MD!='lido' else (lambda i:False)
def mix(o,i):
    if KA(i): o.data=CAm
zt=TZ+.75; av=lambda p:np.hypot(p[0],p[1])<(1.0 if MD!='ket' else 1.75) and p[2]<(2.0 if MD!='ket' else 4.6)
OU=Bg(NAm,56,((-3.2,3.2),(-1.5,3.0),(zt,5.0)),2,avoid=av); IN=Bg(NAm,5,((-3.,3.),(-1.4,1.5),(-5.0,-3.0)),8); [mix(o[0],i) for i,o in enumerate(OU.o)]
EV=dict(trpv=[(62,150)],lido=[(10,22),(40,52),(70,82),(100,112)],ket=[(38,112)])[MD]; op=lambda f:max(ss(f,a-4,a+4)*(1-ss(f,b-3,b+5)) for a,b in EV)
ZM=(1.75 if MD!='ket' else 1.45)+Z0*0+ (0 if MD!='ket' else 0); ix=sorted(range(56),key=lambda i:np.linalg.norm(OU.o[i][1]-A_([0,-.9,2.6]))); TR=[]
for a,b in EV:
    for t in np.arange(a+5,b-2,2.4 if MD=='lido' else 3.2):
        if len(TR)<34: TR.append((ix[len(TR)],float(t),A_([q.uniform(-2.8,2.8),q.uniform(-1.2,.8),q.uniform(-5.0,-2.6)])))
dn=dict(trpv='ibuprofen',lido='lidocaine',ket='ketamine')[MD]; dm=molecule(dn,(.32,.62,.92) if MD=='lido' else (.62,.36,.80),.135); DR=[inst(dm) for _ in range(6)] if MD!='trpv' else []
gl=molecule('glu',(.98,.55,.10),.105); GU=[inst(gl) for _ in range(4)] if MD=='ket' else []
view=std((.35,-11.6,1.5),(0,0,(-.15,-.05,.55)[('trpv','lido','ket').index(MD)]),fs=2.4); ht=cyc.area('heat',(0,-2.5,6),(0,0,.5),2.2,0,(1.,.30,.10))
hw=[(inst(ball(see('hw',(1.,.45,.15),.20),3,(1,1,.10))),i) for i in range(5)] if MD=='trpv' else []
def frame(f):
    k=op(f); opn(k); OU.go(f); IN.go(f); h=ss(f,14,52)*(1-ss(f,128,156)); ht.data.energy=900*h if MD=='trpv' else 0
    for o,i in hw: w=((f/60.+i/5.)%1); s=h*math.sin(np.pi*w); put(o,(0,.2,5.0-3.9*w),s=(max(1.7*s,.01),max(1.2*s,.01),max(.5*s,.01)),hide=s<.03)
    if MD=='trpv': [m.node_tree.nodes['Principled BSDF'].inputs['Emission Color'].__setattr__('default_value',(1,.25,.08,1)) or m.node_tree.nodes['Principled BSDF'].inputs['Emission Strength'].__setattr__('default_value',.28*h) for m in (m1,m2)]
    for j,(i,t,e) in enumerate(TR):
        o=OU.o[i][0]; p0=OU.pos(i,f); w=ss(f,t-22,t-4); u=np.clip((f-t+4)/9.,0,1); e_=ss(f,t+5,t+36); a=A_([0,-.42,ZM]); b=A_([0,-.42,Z0-1.6-(.6 if MD=='trpv' else 0)]); p=p0*(1-w)+a*w+A_([0,-1.2*math.sin(np.pi*w) if MD=='ket' else 0,0]); p=p*(1-u)+b*u; put(o,p*(1-e_)+(e+.12*A_([math.sin(f*.05+j),0,math.cos(f*.045+j)]))*e_)
    wb=lambda j:.10*A_([math.sin(f*.05+j),0,math.cos(f*.045+j)])
    for j,o in enumerate(DR):
        if MD=='lido':   # outside -> between the lipids -> inside -> up into the pore
            t=56+9*j; g=1 if j%2 else -1; x=g*(1.75+.42*(j//2)); a=ss(f,t-40,t-6); m_=ss(f,t,t+34); c_=ss(f,112,146) if j==0 else 0; p=A_([g*4.9,-1.15,2.9-.2*j])*(1-a)+A_([x,-.80,1.45])*a; p=p*(1-m_)+A_([x*.92,-.80,-1.65-.35*(j%3)])*m_; p=p*(1-c_)+A_([0,-.72,-.30])*c_+A_([0,-.3,-.75])*math.sin(np.pi*c_)
        else:
            t=84+7*j; g=-1 if j%2 else 1; a=ss(f,t-34,t); c_=ss(f,98,122) if j==0 else 0; p=A_([g*4.9,-1.5,3.6])*(1-a)+A_([g*(1.75+.25*j),-1.35,1.0+.62*j])*a; p=p*(1-c_)+A_([0,-.74,Z0+.10])*c_+A_([-.2,-.55,.9])*math.sin(np.pi*c_)
        put(o,p+wb(j)*(1-c_),A_([f*.02+j,.3,f*.015])*(1-c_)+A_([.2,.3,1.2])*c_)
    for i,((e,up,g,x),o) in enumerate(zip(CL_,GU)):
        c_=ss(f,8+4*i,32+4*i); put(up,(0,0,-.14*c_),(0,.16*(1-c_)*-g,0)); p=A_([g*(3.4+.3*i),-1.3,3.6+.5*i])*(1-c_)+(A_(e.location)+A_([.34*g*0-.05*g,-.46,.55]))*c_; put(o,p,A_([f*.02,i,f*.02])*(1-c_)+A_([.2,.4,.3])*c_)
