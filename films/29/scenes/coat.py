# two germs side by side. left: complement C3b covers it, C5a drifts off, a ring punches holes. right: typhoid in its sugar coat, complement slides off. 0..220
exec(open(HERE+'/lib.py').read()); r=R3(8); LX,RX=-1.72,1.72; L_,R_=1.55,.60
def body(m,L=L_,R=R_): t=np.linspace(-1,1,90); return tubedr(np.column_stack([0*t,0*t,t*L]),R*np.sqrt(np.clip(1-np.abs(t)**6,0.0005,1)),m,48)
EL,ER=empty((LX,0,.55)),empty((RX,0,.55)); BL=inst(body(F_('ecb',(.60,.40,.17),bump=.55,nscale=5,coat=.3)),par=EL); inst(body(F_('syb',(.20,.46,.28),bump=.55,nscale=5,coat=.3)),par=ER)
CT=inst(body(see('vic2',(.98,.80,.40),.15,rough=.25,coat=.5),L_+.30,R_+.33),par=ER)
def surf(t,a,L=L_,R=R_): q=R*math.sqrt(max(1-abs(t)**6,.0005)); return A_([q*math.cos(a),-q*math.sin(a),t*L]),A_([math.cos(a),-math.sin(a),0 if abs(t)<.8 else np.sign(t)*(abs(t)-.8)*5])
sg=F_('vis',(.98,.78,.34),coat=.3)   # the sugar coat: a dense lawn of short chains
hm=[tubed(np.column_stack([.035*np.sin(np.linspace(0,7,14)+k),.035*np.cos(np.linspace(0,6,14)+k)-.035,np.linspace(0,.32,14)]),.012,sg,5) for k in range(4)]
for i in range(620):
    t=2*(i+.5)/620-1; a=i*2.39996; 
    if math.sin(a)<-.35: continue
    p,n=surf(t*.985,a); o=inst(hm[i%4],p,par=ER); o.rotation_euler=Vector(n).to_track_quat('Z','Y').to_euler()
fm=F_('flg',(.60,.76,.56),coat=.2)
for E,k in ((EL,0),(ER,5)):
    for i in range(6): u=np.linspace(0,1,60); a=i*1.05+k; P=np.column_stack([.45*math.cos(a)+u*1.0*math.cos(a)+.10*np.sin(u*20+i),.3+.45*abs(math.sin(a))+0*u+.10*np.cos(u*20+i),-1.1-u*3.6]); tube(P,.028,fm,6,E)
c3=beads([[0,0,.02],[.07,0,.11],[-.05,.04,.13],[.0,-.05,.20],[.06,.03,.24]],[.085,.08,.08,.08,.065],F_('c3b',(.30,.66,.92),bump=.2,coat=.4),l=2); c5=ball(glow('c5a',(1.,.55,.16),1.1),2,(.07,)*3); mc=F_('mac',(.86,.30,.46),bump=.2,coat=.4)
cy=lambda R,z0,z1,n: data(np.stack([np.outer(np.full(30,1),np.cos(np.linspace(0,2*np.pi,n)))*1*R,np.outer(np.full(30,1),np.sin(np.linspace(0,2*np.pi,n)))*R,np.repeat(np.linspace(z0,z1,30)[:,None],n,1)],-1).reshape(-1,3),grid(30,n),mc)
sm9=beads([[0,0,-.10],[0,0,0],[0,0,.10],[.03,0,.19]],[.05,.05,.055,.07],mc,l=2)
SL_=[]   # C3b on the left germ
for i in range(190):
    t=2*(i+.5)/190-1; a=i*2.39996
    if math.sin(a)<-.25: continue
    p,n=surf(t*.97,a); o=inst(c3,par=EL); o.rotation_euler=Vector(n).to_track_quat('Z','Y').to_euler(); SL_.append((o,p,n,r.uniform()**.75,r.normal(0,1,3)))
MA=[]    # membrane attack rings: nine parts each, facing the camera
for k,(t,a,t0) in enumerate(((.30,1.25,112),(-.36,1.9,132),(-.02,1.72,150),(.68,1.80,164))):
    p,n=surf(t,a); e=empty(tuple(p)); e.parent=EL; e.rotation_euler=Vector(n).to_track_quat('Z','Y').to_euler(); S=[(inst(sm9,par=e),2*np.pi*j/12) for j in range(12)]; dk=inst(ball(F_('hole',(.05,.015,.02),rough=.9,coat=0,mottled=.0),3,(.125,.125,.03)),(0,0,.035),par=e); MA.append((e,S,dk,t0,n,p))
SR=[(inst(c3),r.uniform(),r.uniform(-.9,.9),r.uniform(.2,2.9),r.uniform(0,6,3)) for _ in range(26)]   # C3b that cannot hold on
FR=[(inst(c3),A_([r.uniform(-3.4,3.4),r.uniform(-1.8,1.4),r.uniform(-5.2,5.4)]),r.uniform(0,6,3)) for _ in range(54)]; FA=[(inst(c5),r.uniform(),r.uniform(-.8,.8),r.uniform(.3,2.8),r.normal(0,1,3)) for _ in range(46)]
IN=[(inst(ball(F_('ecb'),2,(1,)*3)),k%3,r.uniform(),r.normal(0,1,3)) for k in range(36)]; rb=Drift(7,(-8,8),(5,9),(-6,6),1.6,.06,3); view=std((.5,-13.2,1.2),(0,0,.15))
def frame(f):
    a=2*np.pi*f/120; put(EL,(LX,0,.55+.06*math.sin(a)),(.03*math.sin(a),.06*math.sin(a),.12*math.sin(a*.5))); put(ER,(RX,0,.55+.06*math.cos(a)),(.03*math.cos(a),-.05*math.sin(a+1),.12*math.cos(a*.5))); rb.go(f)
    for o,p,n,u,v in SL_:
        k=ss(f,4+110*u,30+110*u); near=max([ss(f,m[3]-34,m[3]-12) for m in MA if np.linalg.norm(p-m[5])<.34]+[0]); put(o,p*1.+(n*1.6+v*.5)*(1-k),s=(1-near)*min(1,k*6)*1.05+1e-4,hide=k<=0)
    for e,S,dk,t0,n,p in MA:
        for j,(o,b) in enumerate(S): k=ss(f,t0-26+j*2.0,t0-8+j*2.0); put(o,(.17*math.cos(b)*(1+3*(1-k)),.17*math.sin(b)*(1+3*(1-k)),.10+1.1*(1-k)),(0,0,b),hide=k<=0)
        dk.scale=(max(ss(f,t0+16,t0+22),1e-3),)*3; dk.hide_render=f<t0+16
    for o,i,u,v in IN:
        t0=MA[i][3]+22; g=(f-t0-u*30)/34.
        if g<0: put(o,hide=True); continue
        q=g%1; w=A_([LX,0,.55])+MA[i][5]+MA[i][4]*(.1+1.0*q)+v*.22*q; put(o,w,s=.045*(1-q)+.004,hide=False)
    for i,(o,u,t,ang,rt) in enumerate(SR):
        q=(f/70.+u)%1; p,n=surf(t,ang,L_+.30,R_+.33); d=1.7*abs(2*q-1)**1.3+.10; sl=(q-.5)*.9; put(o,A_([RX,0,.55])+p+n/np.linalg.norm(n)*d+A_([0,0,-sl]),rt+f*.03,s=1.05*min(1,9*q,9*(1-q))+1e-4)
    for o,p,rt in FR: x=p+.16*A_([math.sin(f*.04+rt[0]),math.sin(f*.03+rt[1]),math.cos(f*.035+rt[2])]); bad=abs(x[1])<1.2 and min(abs(x[0]-LX),abs(x[0]-RX))<1.15 and abs(x[2]-.55)<2.3; put(o,x,rt+f*.02,hide=bad)
    for o,u,t,ang,v in FA:
        q=(f/80.+u)%1; on=f>30+60*u; p,n=surf(t,ang); put(o,A_([LX,0,.55])+p+(n*1.8+v*.45)*q+A_([0,-.3*q,.5*q]),s=min(1,6*q,3*(1-q))+1e-4,hide=not on)
