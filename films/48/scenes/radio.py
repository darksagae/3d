# radioactive iodine. 0-70 it is pulled in like ordinary iodine and stored (yellow-green, glowing); 40-200 short rays (thin light lines) cross the cells; 80-215 the cells die one by one and the pool shrinks, scar stays
exec(open(HERE+'/lib.py').read());  r=R3(8); CZ=.75; R0=2.36; F=Fol((0,0,CZ),R0,20,seed=3); 
for i,(x,z,R) in enumerate(((-3.55,4.7,1.7),(3.7,4.9,1.8),(.1,5.75,1.6),(-3.6,-3.5,1.8),(3.65,-3.35,1.7),(.1,-4.35,1.55))): g=Fol((x,.6,z),R,14,seed=20+i,l=4,ph=.2*i); g.set(.46)
cw=see('fcw',(.84,.20,.16),.25,rough=.3,coat=.4); PA=[]
def arc(a0,a1,R=2.86): a=np.linspace(a0,a1,120); return np.column_stack([R*np.cos(a),0*a-.05,CZ+R*np.sin(a)])
WA=[(np.radians(125),np.radians(236)),(np.radians(55),np.radians(-56))]
for a,b in WA: P=arc(a,b); d0,d1=P[0]-P[4],P[-1]-P[-5]; P=np.vstack([P[0]+d0*np.linspace(26,1,24)[:,None],P,P[-1]+d1*np.linspace(1,26,24)[:,None]]); PA.append(P); tube(P,.27,cw,20)
rb=rbcd(.215); RB=[(inst(rb),w,u,r.uniform(0,6,3)) for w in (0,1) for u in np.arange(9)/9]
def on(P,u): x=np.clip(u,0,1)*(len(P)-1); i=min(int(x),len(P)-2); return P[i]+(P[i+1]-P[i])*(x-i)
rm=ball(glow('i131',(.55,1.,.16),1.6),2,(.052,)*3); q_=R3(4); IO=[]
for i in range(54): a=q_.uniform(0,6.28); a0=a if abs(math.cos(a))>.35 else a+.9; IO.append((inst(rm),a0,q_.uniform(.15,1.55),2+q_.uniform(0,58),q_.normal(0,1,3),q_.uniform()))
ry=glow('ray',(.80,1.,.45),2.6); rt_=tubed([[0,0,0],[.35,0,0],[1.,0,0]],.011,ry,6); RY=[(inst(rt_),i%54,q_.uniform(),q_.uniform(0,6.28),q_.uniform(.38,.72)) for i in range(60)]
scm=F_('sca',(.90,.72,.68),bump=.5,nscale=3); SC=[inst(tubedr(np.column_stack([(R0-.35+.10*k)*np.cos(t:=np.linspace(k*.9,k*.9+2.4,70)),-.30-.05*k+0*t,CZ+(R0-.35+.10*k)*np.sin(t)+.05*np.sin(t*9)]),.075*np.sin(np.linspace(.1,3.04,70)),scm,8)) for k in range(7)]
od=np.argsort(F.jit[:,2]); view=std((.5,-13.0,1.9),(.0,0,.55),fs=2.6)
def frame(f):
    k=np.ones(20); 
    for j,m in enumerate(od[:18]): k[m]=1-ss(f,84+j*6.2,102+j*6.2)
    sh=ss(f,100,225); F.set(.62,0,k=k); Vx=A_([v.co[:] for v in F.P.data.vertices]); setv(F.P,(Vx-F.c)*(1-.62*sh)+F.c)
    for o,w,u,rt in RB: x=(u+f/170.)%1; put(o,on(PA[w],x),rt+x*9)
    for j,o in enumerate(SC): s=ss(f,110+j*12,170+j*10); put(o,s=(1-.32*sh,1,1-.32*sh),hide=s<=.02); o.location=(0,.55*(1-s),CZ*.32*sh)
    pos=[]
    for o,a,rr,t,v,u in IO:
        x=min(max((f-t)/64.,0),1); w=1 if math.cos(a)>0 else -1; s0=A_([w*4.6,-.6,CZ+2.2*math.sin(a)+1.*v[0]]); p1=A_([2.80*math.cos(a),-.62,CZ+2.80*math.sin(a)]); p2=A_([rr*math.cos(a+.3*v[1]),-.66,CZ+rr*math.sin(a+.3*v[1])])*1.; z=ss(x,0,.45); y=ss(x,.45,1); p=(s0*(1-z)+p1*z)*(1-y)+p2*y; c=A_([0,-.66,CZ]); p=c+(p-c)*(1-.45*sh*y); pos.append(p); put(o,p+.02*np.sin(f*.1+v*3),s=1-.9*ss(f,185+40*u,212+27*u)+1e-3,hide=x<=0)
    for o,i,u,a,L in RY:
        x=(f/26.+u)%1; b=f-26*x; n=int(b//26); a2=a+n*2.4; ok=b>IO[i][3]+50 and b<196; put(o,pos[i]+A_([math.cos(a2)*.55*x,-.10,math.sin(a2)*.55*x]),(0,-a2,0),s=(L*ss(x,0,.3)*(1-ss(x,.6,1))+1e-3,1,1),hide=not ok)
