# the net is taken apart (0-160): plasminogen on the threads wakes up (18-60) and cuts them (50-140), pieces and red cells float away. MODE=txa: tranexamic acid covers plasminogen, it lets go, the net stays
exec(open(HERE+'/lib.py').read()); TX=os.environ.get('MODE')=='txa'; q=R3(5); r=R3(31); L=.92
fg=F_('fib',(.93,.70,.34),bump=.3,nscale=6,coat=.3); FM=beads([[0,0,-L/2],[.03,0,-L/2+.10],[0,0,0],[.03,0,L/2-.10],[0,0,L/2]]+[[0,0,z] for z in np.linspace(-L/2,L/2,13)],[.105,.08,.095,.08,.105]+[.042]*13,fg,l=2); SR=[]
for i in range(17): a=q.uniform(-1.25,1.25) if i%3 else q.uniform(1.0,2.1); c=A_([q.uniform(-2.4,2.4),q.uniform(-1.1,1.5),q.uniform(-2.9,3.4)]); SR.append((c,A_([math.cos(a),q.uniform(-.12,.12),math.sin(a)])))
SR=[(c,u/np.linalg.norm(u)) for c,u in SR]; pc=F_('plg',(.46,.50,.72),bump=.3,nscale=6,coat=.35); PG=blob(pc,11,.19,3,.55); PN=blob(glow('pln',(.96,.20,.46),.22),11,.19,3,.55); tx=beads([[-.07,0,0],[.06,0,.03],[0,.05,-.05]],[.075,.07,.06],glow('txm',(.55,.95,.92),.30),l=2)
CT=[]   # cut places: thread, position along it, time
for s,(c,u) in enumerate(SR):
    for k in (-1.6,.2,1.9): CT.append((s,k+r.uniform(-.4,.4),50+len(CT)*1.35))
CT=[(s,k,t) for (s,k,_),t in zip(CT,r.permutation([a[2] for a in CT]))]
PL=[(inst(PG),inst(PN),c,i,r.uniform(0,6,3),r.normal(0,1,3)) for i,c in enumerate(CT)]
RD=[]
for s,(c,u) in enumerate(SR):
    n=np.cross(u,[0,1,0]); n/=np.linalg.norm(n); m=np.cross(u,n); az=math.atan2(u[0],u[2]); rx=-math.asin(float(np.clip(u[1],-1,1)))
    for row in range(3):
        for k in range(-5,6):
            a=k*L*.98+(row%2)*L/2; p=c+u*a+(n*math.cos(2.09*row)+m*math.sin(2.09*row))*.085; ds=[(t+16*abs(a-kk),kk) for ss_,kk,t in CT if ss_==s]; t,kk=min(ds); RD.append((inst(FM),p,A_([rx,az,0]),t+r.uniform(0,7),r.normal(0,1,3),r.uniform(-2,2,3)))
RM=rbcd(.52); q2=R3(3); P,ks=pack(34,np.full(34,.58),(-3.0,3.0),(-3.6,4.0),3); RB=[(inst(RM),A_([P[i,0],q2.uniform(-.7,1.2),P[i,1]]),88+i*2.0*.9,r.uniform(0,6,3)) for i in ks[:26]]
TX_=[(inst(tx),i%len(PL),r.normal(0,1,3),r.uniform(0,6,3)) for i in range(102 if TX else 0)]
fog(3.6,.4); view=std((.7,-12,1.2),(0,0,.25),fs=1.5)
def frame(f):
    for a,b,(s,k,t),i,rt,v in PL:
        c,u=SR[s]; p=c+u*k+A_([.05,-.24,.10]); w=ss(f,t-34,t-20)
        if TX:
            g=ss(f,20+i*.9,44+i*.9); e=1-(1-ss(f,40+i*.9,175+i*.9))**1.5; put(a,p+A_([5.5+1.2*v[0],-.5,1.6*v[2]])*e,rt+f*.012*e,hide=False); put(b,hide=True); continue
        a.hide_render=w>.5; b.hide_render=w<=.5; go=max(0,f-t-6); q_=p+A_([.012*go+.10*math.sin(go*.08),-.012*go,.010*go*v[2]]); 
        for o,on in ((a,w<=.5),(b,w>.5)): put(o,q_,rt+go*.03,s=1+.18*math.sin(np.pi*w),hide=not on)
    for o,p,re,t,v,rs in RD:
        d=0 if TX else max(0,f-t); e=d*d/(d+16.) ; put(o,p+A_([.050,-.010,.004])*e+v*A_([.012,.008,.016])*e,re+rs*.013*e)
    for o,p,t,rt in RB: d=0 if TX else max(0,f-t); e=d*d/(d+30.); put(o,p+A_([.085*e,0,.10*math.sin(e*.05+rt[0])*min(1,e/20)]),rt+A_([0,.03*e,0]),hide=p[0]+.085*e>6.6)
    for o,j,v,rt in TX_:
        a,_,(s,k,t),i,*_r=PL[j]; t1=6+j*.9+abs(v[1])*6; u=ST(np.clip((f-t1)/30.,0,1)); pp=A_(a.location); q_=pp+v/np.linalg.norm(v)*A_([.20,.16,.20])+A_([0,-.10,0]); st=A_([-6.6-abs(v[0]),-1.0,pp[2]+1.6*v[2]*.6]); put(o,st*(1-u)+q_*u,rt+f*.02*(1-u),hide=False)
