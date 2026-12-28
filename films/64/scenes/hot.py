# a numb hand rests on a hot pan (0-72), then lifts and turns: the palm is burned (76-128), hold to 160
exec(open(HERE+'/lib.py').read()); r=R3(4)
V,F,J=hand(flex=[(-.04,.10,.06),(-.05,.10,.06),(-.03,.12,.07),(.0,.14,.08)],arm=5.); N0=normals(V,F)
scn.cycles.transparent_max_bounces=48
BL=[]   # blister centres on the palm side: finger pads and the mound of the palm
for i,(Q,rr) in enumerate(J[0]): BL+=[(Q[3]*.7+Q[2]*.3+A_([0,-rr*.7,0]),(.15,.19,.13,.11)[i])]+([((Q[1]*(.35+.1*i)+Q[2]*(.65-.1*i))+A_([0,-rr*.9,0]),(.10,.17)[i-1])] if i in (1,2) else [])
BL+=[(A_([-.38,-.32,1.38]),.30),(A_([.02,-.32,1.55]),.17),(A_([.42,-.32,1.60]),.23),(A_([-.50,-.34,.80]),.16)]
def burn(V,N,c,g=1.):
    red=np.zeros(len(V)); bl=np.zeros(len(V))
    for p,s in BL: d=np.linalg.norm(V-p,axis=1)*(1+.30*nz(V,5,3)); red=np.maximum(red,1-sm((d-s*1.3)/(s*.8))); bl=np.maximum(bl,1-sm((d-s*.62)/(s*.22)))
    k=np.clip(-N[:,1]*2,0,1); c=paint(c,red*k*.9*g,(.50,.055,.045)); return paint(c,bl*k*.92*g,(.80,.60,.44))
bl=np.zeros(len(V)); 
for p,s in BL: bl=np.maximum(bl,np.sqrt(np.clip(1-(np.linalg.norm(V-p,axis=1)*(1+.30*nz(V,5,3))/(s*.95))**2,0,1))*s*.36)
V=V+N0*(bl*np.clip(-N0[:,1]*2,0,1))[:,None]; C,_=handcol(V,F,J,burn); H=handobj(None,V,F,C); H.rotation_mode='QUATERNION'
# pan, seen from outside
al=F_('pan',(.20,.19,.19),rough=.38,bump=.25,nscale=14,mottled=.35,coat=.15); al.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=.75
a=np.linspace(0,2*np.pi,160); PR=[(3.7,-2.0),(4.1,-1.75),(4.3,-1.2),(4.42,1.6),(4.55,1.95),(4.72,2.02),(4.75,2.12),(4.60,2.16),(4.40,2.05),(4.28,1.6),(4.2,.6)]; PC=A_([-1.1,4.95,0]); obj(np.concatenate([np.column_stack([R*np.cos(a),R*np.sin(a),0*a+z])+PC for R,z in PR]),grid(len(PR),160)[:,::-1],al)
R_,T_=np.meshgrid(np.linspace(0,4.25,30),a,indexing='ij'); st=np.stack([R_*np.cos(T_),R_*np.sin(T_),1.35+.05*nz(np.stack([R_*np.cos(T_),R_*np.sin(T_)],-1).reshape(-1,2),2.2,3).reshape(R_.shape)],-1).reshape(-1,3)+PC; obj(st,grid(30,160),F_('stew',(.42,.13,.03),rough=.25,bump=.5,nscale=4,mottled=.4,coat=.5))
# charcoal
bk=F_('coal',(.035,.03,.03),rough=.9,bump=.6,nscale=6,coat=0); hot=glow('ember',(.80,.07,.008),1.15); hot.node_tree.nodes['Principled BSDF'].inputs['Base Color'].default_value=(.3,.03,.01,1)
for i in range(150):
    x,y=r.uniform(-6.5,5.5),r.uniform(.2,6); s=r.uniform(.28,.55); inst(ball(bk if r.uniform()<.62 else hot,2,(1,.8,.75),b=.22,seed=i),(x,y,-3.3-r.uniform(0,.7)),r.uniform(0,6,3),s)
world(col=(.30,.14,.09),k=.7,bg=(.022,.012,.010)); cyc.area('k',(-5,-10,9),(0,0,0),5,1250,(1,.93,.86)); cyc.area('fire',(0,.0,-3.4),(0,.5,4),4,420,(1,.34,.08)); cyc.area('f',(6,-11,0),(0,0,0),7,420,(.8,.86,1)); cyc.area('r',(8,5,8),(0,0,0),4,900,(1,.72,.52)); c_=kit.camera(42)
PM=[ball(soft(f'smk{k}',(.70,.70,.74),a_,2.2),3,b=.12,fr=2,seed=k) for k,a_ in enumerate((.16,.13,.10,.07,.045,.022))]; SM=[(inst(PM[0]),r.uniform(-1.5,.9),r.uniform(),r.uniform(0,6),r.uniform(.8,1.25)) for _ in range(90)]
from mathutils import Quaternion as Qn
q0=Qn((0,1,0),math.radians(-38))@Qn((0,0,1),math.pi); q1=Qn((0,1,0),math.radians(-20))@Qn((1,0,0),math.radians(-12))@Qn((0,0,1),math.radians(6))
def frame(f):
    u=ss(f,76,126); H.rotation_quaternion=q0.slerp(q1,u); p0=A_([1.35,.20,-.95]); p1=A_([.75,-2.6,-1.35]); H.location=tuple(p0*(1-u)+p1*u+A_([0,-1.4*math.sin(math.pi*u),0])+A_([0,0,.015*math.sin(f*.12)]))
    for o,x,ph,w,g in SM:   # puffs rise, widen and thin out; one life is 70 frames
        n=(f-6)/70.-ph; b=n%1; born=f-b*70; on=n>=0 and born<92
        o.hide_render=not on
        if on: o.data=PM[min(int(b*6),5)]; put(o,(x+.16*math.sin(b*7+w)*(.3+b)-.25*b,.02-.25*b,.25-.65*x+3.3*b*g),(w,b*2,0),(.10+.52*b)*g)
    kit.look(c_,(.5,-13.2,2.9),(.0,0,.05)); c_.data.dof.use_dof=False
