# a small vessel of the new kidney just after the clamps are opened: antibodies cover the lining, complement burns it, platelets and fibrin close it, the blood slows, piles up and stops, and turns dark. 0..210
exec(open(HERE+'/lib.py').read()); r=R3(5); ZV=.85; R0=1.75; blood=F_('rbq',(.46,.010,.010),bump=.2,nscale=9,mottled=.3,coat=.1)
T=Tube(x=(-6.2,6.2),z=ZV,y=.0,wall=.30,n=0,m=F_('ti2',(.86,.46,.38),bump=.3,nscale=4,coat=.3)); collagen(46,(-8,8),(1.6,4.8),(-6.6,-1.4),4); collagen(16,(-8,8),(.2,4),(3.4,6.6),7)
# tubules of the kidney beside the vessel, cut across, so that one sees where we are
tb=F_('tbo',(.90,.66,.58),bump=.3,coat=.25)
for x,z,R in ((-2.35,-3.35,1.12),(.25,-3.75,1.2),(2.75,-3.3,1.08),(-1.1,-5.7,1.0),(1.6,-5.9,1.05)):
    for k in range(9): a=2*np.pi*k/9+x; o=inst(ball(tb,3,(R*.33,.30,R*.27),b=.05,seed=k),(x+R*.74*math.cos(a),.15,z+R*.74*math.sin(a)),(0,-a,0)); inst(ball(F_('nu'),2),(x+R*.80*math.cos(a),-.12,z+R*.80*math.sin(a)),s=R*.095)
en=ball(F_('enl',(.92,.50,.42),coat=.3),3,b=.05); bu=F_('enb',(.46,.16,.16),bump=.5,coat=.1); eb=ball(bu,3,b=.12); nu=ball(F_('nu'),2); EN=[]; SX=[]
for s in (-1,1):
    for x in np.arange(-5.8,5.9,.92): EN.append((inst(en,(x,-.04,ZV+s*(R0+.05))),inst(eb,(x,-.04,ZV+s*(R0+.05))),inst(nu,(x,-.13,ZV+s*(R0+.05)),s=(.13,.05,.05)),x,s,r.uniform()))
FL=[]
for s in (-1,1):
    for i,x in enumerate(np.arange(-3.9,4.0,.36)): y=-.10-.12*(i%2); o=flag(1+i%2,(.95,.30,.22) if i%2 else (.98,.80,.30)); put(o,(x,y,ZV+s*(R0-.04)),(0,0 if s<0 else np.pi,0),.95); FL.append((o,x,y,s))
Y=beads(A_([[0,0,.42],[0,0,.32],[0,0,.22],[.09,0,.14],[.15,0,.03],[-.09,0,.14],[-.15,0,.03]]),A_([.062,.055,.062,.055,.064,.055,.064]),F_('igg',(.92,.74,.20),coat=.3),l=2); AB=[(inst(Y),x,y,s,6+44*r.uniform(),r.normal(0,1,3)) for _,x,y,s in FL]; FA=[(inst(Y),r.uniform(),r.uniform(-1.1,1.1),r.uniform(-.9,-.3),r.uniform(0,6,3)) for _ in range(20)]
c3=beads([[0,0,.02],[.07,0,.11],[-.05,.04,.13],[.0,-.05,.20],[.06,.03,.24]],[.085,.08,.08,.08,.065],F_('c3b',(.30,.66,.92),bump=.2,coat=.4),l=2); C3=[(inst(c3),r.uniform(-3.7,3.7),r.choice([-1,1]),46+44*r.uniform(),r.normal(0,1,3)) for _ in range(54)]
pt=F_('plt',(.90,.80,.56),bump=.4,nscale=7,coat=.25); pm=[beads(np.vstack([[0,0,0],R3(k).normal(0,.13,(6,3))]),[.15]+[.075]*6,pt,l=2) for k in range(3)]; PL=[]
for s in (-1,1):
    for i,(x,h) in enumerate(pack(58,lambda x,h:h<.95*math.exp(-(x/2.6)**2)+.18,(-3.6,3.6),(.12,1.2),.235,3 if s<0 else 8)): PL.append((inst(pm[i%3]),x,h,s,84+40*h+16*r.uniform(),r.uniform(0,6,3)))
fb=F_('fbn',(.96,.88,.70),coat=.2); FI=[]
for i in range(46): x=r.uniform(-3.2,3.2); L=r.uniform(1.6,3.4); th=r.uniform(-1.2,1.2); u=np.linspace(-.5,.5,26); FI.append((inst(tubed(np.column_stack([u*L*math.cos(th),.06*np.sin(u*9+i),u*L*math.sin(th)+.10*np.sin(u*7+i)]),.018,fb,5)),x,r.uniform(-.85,.85),118+50*r.uniform()))
# red cells: flow, slow down and jam. phase runs with a falling speed
me=data(_Xr*.46,_Fr,blood); q=pack(74,lambda x,z:abs(z)<R0-.36,(-5.9,5.9),(-1.4,1.4),.62,5); RB=[(inst(me),x,z,r.uniform(-.05,.55),r.uniform(0,6,3),r.uniform()) for x,z in q]
sp_=np.array([.060*(1-.18*ss(f,20,70))*(1-ss(f,84,150)) for f in range(400)]); PHX=np.concatenate([[0],np.cumsum(sp_)]); LX=11.8; view=std((.4,-13.0,1.3),(0,0,-.15)); BS=blood.node_tree.nodes['Principled BSDF'].inputs['Base Color'].links[0].from_node
dk=see('dark',(.10,.05,.20),.0,rough=1.,coat=0)
def frame(f):
    a=2*np.pi*f/120; X0=PHX[f]; dm=ss(f,70,140); T.set(lambda x:R0+0*x)
    for o,b,n_,x,s,u in EN: k=ss(f,66+40*u,104+40*u); put(o,s=A_([.44*(1-.55*k),.10,.085])*max(1-k,.01),hide=k>.98); put(b,s=A_([.44*(1-.40*k),.11,.085*(1+.5*k)])*max(k,.01),hide=k<.02); n_.scale=(.13*(1-.5*k),.05,.05)
    for o,x,z,y,rt,u in RB: p=(x+5.9+X0*(1-.16*(z/1.4)**2)*1.)%LX-5.9; jam=ss(f,96,160); put(o,(p,y,ZV+z*(1-.10*jam)+.03*math.sin(a+u*6)*(1-jam)),rt+A_([.3,1,.2])*X0*.9)
    for o,x,y,s,t0,v in AB: k=ss(f,t0,t0+30); e=A_([x,y,ZV+s*(R0-.52)]); st=A_([x-3.6,-.6,ZV+.8*np.tanh(v[2])]); w=ss(f,t0+18,t0+30); put(o,st*(1-k)+e*k,(0,(0 if s<0 else np.pi)+(1-w)*v[1]*2,0),s=min(1,8*k)+1e-4,hide=k<=0)
    for o,u,z,y,rt in FA: p=(u*LX+X0*1.0)%LX-5.9; put(o,(p,y,ZV+z),rt+X0*.5)
    for o,x,s,t0,v in C3: k=ss(f,t0,t0+26); e=A_([x,-.22-.10*abs(v[1]),ZV+s*(R0-.10)]); put(o,e+A_([.7*v[0],-.2,-s*1.2])*(1-k),(0,0 if s<0 else np.pi,0),s=.85*min(1,8*k)+1e-4,hide=k<=0)
    for o,x,h,s,t0,rt in PL: k=ss(f,t0-26,t0); e=A_([x,-.42,ZV+s*(R0-.05-h)]); st=A_([x-3.2,-.55,ZV+s*.35]); put(o,st*(1-k)+e*k,rt+(1-k)*4,s=min(1,8*k)*(.8+.3*k)+1e-4,hide=k<=0)
    for o,x,z,t0 in FI: k=ss(f,t0-14,t0+16); put(o,(x,-.62,ZV+z),s=max(k,.001),hide=k<=0)
    c=1-.62*ss(f,120,205)
    for n in blood.node_tree.nodes:
        if n.type=='BSDF_PRINCIPLED': n.inputs['Emission Color'].default_value=(.10,.03,.22,1); n.inputs['Emission Strength'].default_value=.13*ss(f,120,205)
