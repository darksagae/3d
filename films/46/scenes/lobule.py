# one liver lobule from above: six corners (portal vein, small artery, bile duct), plates of liver cells, central vein. Blood flows in, bile (green) flows out. loop 0..119
exec(open(HERE+'/lib.py').read()); r=R3(6); CZ=.95; R0=2.75; view=std((.0,-13.6,-2.6),(0,0,.05),fs=2.6); HXY=lambda a:A_([math.cos(a),math.sin(a)]); PH=np.pi/6
hexr=lambda a,R:R*math.cos(np.pi/6)/np.cos((a-PH)%(np.pi/3)-np.pi/6)   # distance to the hexagon side, corners at PH+k*60
bed=F_('bed',(.36,.07,.06),rough=.6,bump=.5,nscale=3,mottled=.3); inst(ball(bed,5,(9,.35,9)),(0,.78,0))
cm_=[F_('hp%d'%i,c,rough=.5,bump=.5,nscale=5,mottled=.3,coat=.15) for i,c in enumerate(((.70,.34,.24),(.76,.40,.28),(.66,.30,.21)))]; cu=F_('hpn',(.34,.13,.30),bump=.3)
def cellm(m,sd): v,f=ico(3); p=4.; w=v/(np.abs(v)**p).sum(1)[:,None]**(1/p); return data(w*(1+.05*nz(w,2.3,sd))[:,None],f,m)
CM=[cellm(cm_[i%3],i) for i in range(6)]
nu=ball(cu,2); LN=[]      # lanes (blood spaces): angle, inner radius, outer radius
def plates(cx,cz,full):
    for r0,r1,n in ((.52,1.02,14),(1.02,1.98,28),(1.98,3.2,56)):
        for k in range(n):
            a=2*np.pi*(k+.5)/n; q=r0+.12
            if full: LN.append((2*np.pi*k/n,r0,r1))
            while q<min(r1,hexr(a,R0)-.10):
                w=min(2*np.pi*q/n*.34,.135); aa=a+r.normal(0,.012); x,z=cx+q*math.cos(aa),cz+q*math.sin(aa)
                if abs(x)<4.2 and -7<z<8.5: o=inst(CM[r.integers(6)],(x,.30+r.normal(0,.03),z),(0,-aa,0),(.105,.30,w)); (inst(nu,(x+r.normal(0,.01),-.0+o.location[1]-.30,z),s=(.045,.03,.045)) if full or r.random()<.7 else 0)
                q+=.215
NB=[(0,0)]+[(math.cos(a)*2*R0*math.cos(np.pi/6)*1.03,math.sin(a)*2*R0*math.cos(np.pi/6)*1.03) for a in np.arange(6)*np.pi/3]+[(0,3*R0*1.03),(0,-3*R0*1.03)]
for i,(x,z) in enumerate(NB): plates(x,z+CZ,i==0)
def ring_(p,R,col,th,lum,d=.55):   # open vessel end
    m=F_('v'+str(col),col,bump=.3,coat=.4); t=np.linspace(0,2*np.pi,60); q=np.column_stack([R*np.cos(t),0*t,R*np.sin(t)]); inst(tubed(q,th,m,10),p); inst(ball(F_('lum'+str(lum),lum,rough=.8,coat=0.),3,(1,.12,1)),A_(p)+A_([0,.12,0]),s=R)
for x,z in NB: ring_((x,-.02,z+CZ),.40,(.42,.40,.66),.06,(.20,.03,.05))
ct=F_('septa',(.82,.68,.58),bump=.4,coat=.2); CO=[]
for i,(x,z) in enumerate(NB[:1]):
    for k in range(6):
        a=PH+k*np.pi/3; p=A_([x+math.cos(a)*R0*1.0,-.05,z+CZ+math.sin(a)*R0*1.0]); inst(ball(ct,4,(1,.30,1),b=.10,fr=2.5,seed=k),p+A_([0,.26,0]),s=.50); s_=r.uniform(0,6); d=lambda b,q:A_([math.cos(b)*q,0,math.sin(b)*q]); ring_(p+d(s_,.13),.21,(.36,.40,.68),.045,(.18,.03,.06)); ring_(p+d(s_+2.4,.26),.085,(.84,.22,.18),.040,(.40,.03,.03)); ring_(p+d(s_-2.3,.25),.085,(.40,.66,.30),.036,(.16,.30,.08)); CO.append((a,p+d(s_,.13),p+d(s_-2.3,.25)))
rc=rbcd(.088); RB=[]; bi=ball(glow('bile',(.36,.78,.22),.25),2); BI=[]
# a red cell runs: corner -> along the edge -> inward through its lane, lanes join towards the centre
def lane(k3):   # path for outer lane k3 of 56
    a=2*np.pi*k3/56; c=min(CO,key=lambda c:abs((c[0]-a+np.pi)%(2*np.pi)-np.pi)); k2=int(round(k3/2+1e-6*(1 if k3%4<2 else -1)))%28; k1=int(round(k2/2+1e-6))%14; a2=2*np.pi*k2/28; a1=2*np.pi*k1/14
    un=lambda b,ref:ref+((b-ref+np.pi)%(2*np.pi)-np.pi); a2=un(a2,a); a1=un(a1,a2); he=hexr(a,R0)-.02; ca=un(c[0],a); W=[]
    for t in np.linspace(0,1,10)[1:]: b=ca+(a-ca)*t; q=hexr(b,R0)*(1.0); W.append((q*math.cos(b),q*math.sin(b)))
    for b,q in ((a,he-.12),(a,2.06),(a2,1.88),(a2,1.12),(a1,.94),(a1,.55),(a1,.30)): W.append((q*math.cos(b),q*math.sin(b)))
    P=np.vstack([[c[1][0],c[1][2]-CZ],A_(W)]); s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; u=np.linspace(0,s[-1],90); return np.column_stack([np.interp(u,s,P[:,i]) for i in (0,1)]),c
for k in range(56):
    P,c=lane(k)
    for j in range(3): RB.append((inst(rc),P,(j+r.uniform(0,.8))/3,r.uniform(0,6,3)))
    if k%2==0:
        a=2*np.pi*(k+.5)/56; ca=c[0]; ca=a+((ca-a+np.pi)%(2*np.pi)-np.pi); q0=[(.7+q,a) for q in np.linspace(0,hexr(a,R0)-.78,9)]+[(hexr(a+(ca-a)*t,R0)-.05*(1-t),a+(ca-a)*t) for t in np.linspace(.1,1,8)]; Q=A_([(q*math.cos(b),q*math.sin(b)) for q,b in q0]+[(c[2][0],c[2][2]-CZ)]); u=np.linspace(0,1,90); ui=np.linspace(0,1,len(Q)); Q=np.column_stack([np.interp(u,ui,Q[:,i]) for i in (0,1)])
        for j in range(4): BI.append((inst(bi),Q,(j+r.uniform(0,.7))/4))
at=lambda P,k:P[int(k*89)]*(1-(k*89)%1)+P[min(int(k*89)+1,89)]*((k*89)%1)
def frame(f):
    for o,P,u,rt in RB: k=(f/120.+u)%1; p=at(P,k); put(o,(p[0],-.06-.05*math.sin(rt[0]),p[1]+CZ),rt+A_([0,2*np.pi*f/120,0]),s=min(1,14*k,14*(1-k))+1e-3)
    for o,Q,u in BI: k=(f/120.+u)%1; p=at(Q,k); put(o,(p[0],-.10,p[1]+CZ),s=.036*min(1,14*k,14*(1-k))+1e-4)
