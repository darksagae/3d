# fibrinogen floats, thrombin cuts off the caps (24-80), fibrin joins into threads and a net (50-150), red cells are caught (100-190), factor 13 ties the threads (165-200)
exec(open(HERE+'/lib.py').read()); r=R3(21); L=.92
fg=F_('fib',(.93,.70,.34),bump=.3,nscale=6,coat=.3); cp=ball(F_('cap',(.55,.78,.86),bump=.2,coat=.3),2); FM=beads([[0,0,-L/2],[.03,0,-L/2+.10],[0,0,0],[.03,0,L/2-.10],[0,0,L/2]]+[[0,0,z] for z in np.linspace(-L/2,L/2,13)],[.105,.08,.095,.08,.105]+[.042]*13,fg,l=2)
th=blob(glow('thr',(1.,.42,.10),.50),9,.24,7,.55)
SR=[]   # threads: straight lines that cross each other
q=R3(5)
for i in range(17): a=q.uniform(-1.25,1.25) if i%3 else q.uniform(1.0,2.1); c=A_([q.uniform(-2.4,2.4),q.uniform(-1.1,1.5),q.uniform(-2.9,3.4)]); SR.append((c,A_([math.cos(a),q.uniform(-.12,.12),math.sin(a)])))
RD=[]
for s,(c,u) in enumerate(SR):
    u=u/np.linalg.norm(u); n=np.cross(u,[0,1,0]); n/=np.linalg.norm(n); m=np.cross(u,n)
    for row in range(3):
        off=(n*math.cos(2.09*row)+m*math.sin(2.09*row))*.085
        for k in range(-5,6): RD.append((s,row,c+u*(k*L*.98+(row%2)*L/2)+off,u,abs(k)))
r.shuffle(RD); OB=[]
for i,(s,row,p,u,k) in enumerate(RD):
    o=inst(FM); cs=[inst(cp,(dx,0,dz),s=.055,par=o) for dx,dz in ((.10,.03),(-.10,-.03))]; st=p+r.normal(0,1,3)*A_([1.5,.5,1.7]); t0=46+k*7+row*13+s*2.2+r.uniform(-4,8); az=math.atan2(u[0],u[2]); ry=az; rx=-math.asin(float(np.clip(u[1],-1,1))); OB.append((o,cs,st,p,t0,r.uniform(-3,3,3),A_([rx,ry,0]),r.uniform(0,6,2)))
HT=[(inst(th),i,r.uniform(-3.2,3.2),r.uniform(-1.3,.2),r.uniform(-3,3.6),r.uniform(0,6,3),8+3.0*i) for i in range(18)]
RM=rbcd(.52); P,ks=pack(34,np.full(34,.58),(-3.0,3.0),(-3.6,4.0),3); RB=[(inst(RM),A_([P[i,0],q.uniform(-.7,1.2),P[i,1]]),92+i*2.0,r.uniform(0,6,3),r.uniform(-1,1)) for i in ks[:26]]
x13=beads([[-.12,0,0],[0,0,0],[.12,0,0]],[.05,.065,.05],glow('x13',(.36,.62,1.),.35)); XL=[]
for s1 in range(len(SR)):
    for s2 in range(s1+1,len(SR)):
        c1,u1=SR[s1]; c2,u2=SR[s2]; M=np.stack([u1,-u2],1); t=np.linalg.lstsq(M,c2-c1,rcond=None)[0]; a=c1+u1*t[0]; b=c2+u2*t[1]
        if np.linalg.norm(a-b)<.75 and abs(t[0])<4 and abs(t[1])<4: XL.append((inst(x13),(a+b)/2,b-a,164+len(XL)*.8))
for o,p,d,t in XL: o.scale=(1.6,1.6,1.6)
fog(3.6,.4); view=std((.7,-12,1.2),(0,0,.25),fs=1.5)
def frame(f):
    for o,cs,st,p,t0,rt,re,ph in OB:
        t=(f-t0)/34.; u=ST(np.clip(t,0,1)); idle=A_([.14*math.sin(f*.04+ph[0]),0,.14*math.cos(f*.045+ph[1])]); put(o,(st+idle)*(1-u)+p*u,(rt+f*.008)*(1-u)+re*u); c=ss(f,t0-16,t0-2)
        for j,k in enumerate(cs): sg=1 if j==0 else -1; k.location=(sg*(.10+.55*c),-.3*c,sg*(.03+.35*c)); k.scale=(.055*(1-ss(f,t0+2,t0+16))+1e-4,)*3
    for o,i,x,y,z,rt,t0 in HT: u=ST(np.clip((f-t0)/40.,0,1)); put(o,A_([x*1.5+(6 if x>0 else -6),y,z])*(1-u)+A_([x+.5*math.sin(f*.035+rt[0]),y,z+.5*math.cos(f*.03+rt[1])])*u,rt+f*.02)
    for o,p,t0,rt,sw in RB:   # red cells drift in with the stream and slow down between the threads
        d=(t0-f)/1.; tau=26.; s_=.10*(d if d>0 else 0)+0; x=p[0]-(.10*(d+tau) if d>0 else .10*tau*math.exp(-(-d)/tau)); put(o,(x,p[1],p[2]+.35*sw*(1-math.exp(-abs(x-p[0])/2.))),rt+A_([0,(x-p[0])*.6,0]),hide=x<-6.4)
    for o,p,d,t in XL: k=ss(f,t,t+10); put(o,p+A_([0,-.05,0]),(0,math.atan2(-d[2],d[0]) if abs(d[0])+abs(d[2])>.05 else 0,0),1.6*k+1e-3,hide=k<.01)
