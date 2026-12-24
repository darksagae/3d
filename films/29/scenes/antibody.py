# antibodies at work. left: they cap the spikes of a virus, so it cannot enter. right: they cover the sugar coat of typhoid, complement now sticks, and a macrophage grips the handles and swallows it. 0..240
exec(open(HERE+'/lib.py').read()); r=R3(5); VP=A_([-1.75,0,2.35]); GP=A_([1.25,0,2.05]); L_,R_=1.0,.40; sz=.36
def orient(o,n): o.rotation_euler=Vector(n).to_track_quat('Z','Y').to_euler()
VE=empty(tuple(VP)); inst(ball(F_('vb0',(.86,.56,.16),bump=.6,nscale=7,coat=.35),4,(.72,)*3,b=.05,fr=7),par=VE); sp=beads([[0,0,0],[0,0,.11],[0,0,.22],[.05,.0,.31],[-.05,.0,.31]],[.04,.04,.045,.07,.07],F_('spk',(.90,.30,.20),bump=.2,coat=.4),l=2); SP=[]
for i in range(70):
    z=1-2*(i+.5)/70; a=i*2.39996; n=A_([math.sqrt(1-z*z)*math.cos(a),math.sqrt(1-z*z)*math.sin(a),z]); o=inst(sp,n*.70,par=VE); orient(o,n); SP.append(n)
def body(m,L=L_,R=R_): t=np.linspace(-1,1,90); return tubedr(np.column_stack([0*t,0*t,t*L]),R*np.sqrt(np.clip(1-np.abs(t)**6,0.0005,1)),m,48)
GE=empty(tuple(GP)); inst(body(F_('syb',(.20,.46,.28),bump=.55,nscale=5,coat=.3)),par=GE); inst(body(see('vic2',(.98,.80,.40),.15,rough=.25,coat=.5),L_+.19,R_+.21),par=GE); sg=F_('vis',(.98,.78,.34),coat=.3)
hm=[tubed(np.column_stack([.022*np.sin(np.linspace(0,7,12)+k),.022*np.cos(np.linspace(0,6,12)+k)-.022,np.linspace(0,.205,12)]),.009,sg,5) for k in range(4)]
def surf(t,a,L=L_,R=R_): q=R*math.sqrt(max(1-abs(t)**6,.0005)); return A_([q*math.cos(a),-q*math.sin(a),t*L]),A_([math.cos(a),-math.sin(a),0 if abs(t)<.8 else np.sign(t)*(abs(t)-.8)*5])
for i in range(460):
    t=2*(i+.5)/460-1; a=i*2.39996
    if math.sin(a)<-.35: continue
    p,n=surf(t*.985,a); orient(inst(hm[i%4],p,par=GE),n)
fm=F_('flg',(.60,.76,.56),coat=.2)
for i in range(6): u=np.linspace(0,1,60); a=i*1.05; tube(np.column_stack([.32*math.cos(a)+u*.6*math.cos(a)+.07*np.sin(u*18+i),.2+.3*abs(math.sin(a))+0*u,.7+u*2.0+0*a]),.020,fm,6,GE)
Y=beads(A_([[0,0,.42],[0,0,.32],[0,0,.22],[.09,0,.14],[.15,0,.03],[-.09,0,.14],[-.15,0,.03]]),A_([.062,.055,.062,.055,.064,.055,.064]),F_('igg',(.92,.74,.20),coat=.3),l=2)   # arms at z=0, stem away from the target
IG=[]
for i,n in enumerate(SP):
    if n[1]<.45 and i%2==0: o=inst(Y,par=VE); orient(o,n); IG.append((o,n*1.00,n,8+80*r.uniform()**.8,r.normal(0,1,3)))
for i in range(74):
    t=2*(i+.5)/74-1; a=i*2.39996+.5
    if math.sin(a)<-.3: continue
    p,n=surf(t*.95,a,L_+.19,R_+.21); n=n/np.linalg.norm(n); o=inst(Y,par=GE); orient(o,n); IG.append((o,p-n*.02,n,14+84*r.uniform(),r.normal(0,1,3)))
c3=beads([[0,0,.02],[.07,0,.11],[-.05,.04,.13],[.0,-.05,.20],[.06,.03,.24]],[.085,.08,.08,.08,.065],F_('c3b',(.30,.66,.92),bump=.2,coat=.4),l=2); C3=[]
for i in range(60):
    t=2*(i+.5)/60-1; a=i*2.39996+1.7
    if math.sin(a)<-.3: continue
    p,n=surf(t*.95,a,L_+.17,R_+.19); n=n/np.linalg.norm(n); o=inst(c3,par=GE); orient(o,n); C3.append((o,p,n,92+44*r.uniform(),r.normal(0,1,3)))
FR=[(inst(Y),A_([r.uniform(-3.4,3.4),r.uniform(-.6,1.6),r.uniform(-1.2,5.4)]),r.uniform(0,6,3)) for _ in range(46)]
M=macrophage(1.9,3,feet=(((-.62,-.05,.86),.30,.07),((.62,-.05,.86),.30,.07),((.9,0,-.5),.22,.06),((-.9,0,-.4),.2,.06)),gran=((F_('mg',(.52,.30,.50)),30,.03,.06),),nuc=((.05,-.48,.34,.24,.2),)); fcr=beads([[0,0,0],[0,0,.10],[0,0,.20],[.05,0,.28],[-.05,0,.28]],[.045,.045,.055,.05,.05],F_('fcr',(.36,.78,.52),coat=.4),l=2); RC=[]
for a in np.linspace(.35,np.pi-.35,17): i=int((a%(2*np.pi))/2/np.pi*219); b=M.bd[i]; o=inst(fcr,(b[0],-.42*1.9,b[2]),(0,np.pi/2-a,0),1.1,par=M.e); RC.append(o)
vs_=inst(ball(see('ves',(.97,.88,.94),.17,rough=.2,coat=.6),4)); collagen(30,(-8,8),(3.0,5.2),(-6.6,6.6),4); view=std((.5,-13.0,1.1),(0,0,.0))
def frame(f):
    a=2*np.pi*f/120; put(VE,VP+A_([.06*math.sin(a),0,.07*math.cos(a)-.0]),(0,.10*math.sin(a),.05*math.sin(a))); up=ss(f,96,146); M.at(A_([1.25-.05*math.sin(a),.25,-5.6*(1-up)-1.72*up+.04*math.sin(a)]),(0,.05*math.sin(a)*(1-up),0))
    e=ss(f,150,196); dg=ss(f,200,238); p=GP+A_([.05*math.sin(a+1),0,.06*math.sin(a)])*(1-e); p=p*(1-e)+A_([1.25,-.84,-1.35])*e+A_([0,-.75*math.sin(np.pi*e)*.6,0]); put(GE,p,(0,.10*math.sin(a+2)*(1-e)+1.25*e,0),s=(1-.42*e)*(1-.35*dg)); vr=ss(f,184,206); put(vs_,p,(0,0,0),s=A_([.92,.42,.52])*max(vr,.01),hide=vr<.02)
    # the two arms close over the germ, then open again
    cl=math.sin(np.pi*ss(f,140,206)); M.deform(lambda V:V+np.column_stack([-np.sign(V[:,0])*.42*cl*np.clip((V[:,2]-.7)/1.2,0,1)**1.2*np.minimum(1,np.abs(V[:,0])/.4),0*V[:,0],.42*cl*np.clip((V[:,2]-.6)/1.2,0,1)]))
    for o in RC: q=1-ss(f,150,176); o.scale=(1.1*max(q,.01),)*3; o.hide_render=q<.02
    for o,b,n,t0,v in IG: k=ss(f,t0,t0+24); put(o,b+(n*1.9+v*.6)*(1-k),s=.98*min(1,9*k)*(1-.75*dg*(b is not None and o.parent==GE))+1e-4,hide=k<=0)
    for o,b,n,t0,v in C3: k=ss(f,t0,t0+22); put(o,b+(n*1.6+v*.5)*(1-k),s=.92*min(1,9*k)*(1-.8*dg)+1e-4,hide=k<=0)
    for o,b,rt in FR: x=b+.18*A_([math.sin(f*.04+rt[0]),math.sin(f*.03+rt[1]),math.cos(f*.035+rt[2])]); bad=np.linalg.norm(x-VP)<1.5 or (abs(x[0]-1.25)<1.15 and x[2]>-4 and x[2]<4 and x[1]<1.2); put(o,x,rt+f*.015,s=1.,hide=bad and b[1]<1.3)
