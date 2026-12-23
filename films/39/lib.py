# alveoli cut open: walls are thin sheets with capillaries running in them. fill(stage) changes the content of the middle sac
R0=2.35; CT=[(0,0,R0),(-4.55,.9,2.05),(4.5,-1.0,2.0),(-2.5,4.35,2.1),(2.35,4.0,2.15),(-2.25,-4.4,2.15),(2.7,-4.75,2.05),(.1,8.0,2.),(0,-8.3,2.),(-6.4,-3.1,1.9),(6.5,3.0,2.)]
wl=F_('alw',(.88,.56,.50),bump=.35,nscale=3,mottled=.25,coat=.25); rim=F_('alr',(.84,.46,.42),bump=.25); t2=F_('t2',(.80,.60,.40),bump=.3); r=R3(3); SH=[]; RIN=[]; rme=rbcd(.23)
bk=obj(A_([[-9,1.6,-10],[9,1.6,-10],[9,1.6,11],[-9,1.6,11]],float),A_([[0,1,2,3]]),F_('albk',(.66,.30,.27),bump=.5,nscale=1.5,mottled=.4,coat=.1))
for k,(x,z,R) in enumerate(CT):
    v,f=ico(5); d=v; wob=1+.05*nz(v,2.2,k)+.0*v[:,0]; ridge=.035*np.abs(np.sin(5*np.arctan2(v[:,2],v[:,0])+3*nz(v,1.6,k+5)))**.5; V=v*(R*(wob-ridge))[:,None]*A_([1,.62,1]); kp=V[:,1]>0; SH.append((obj(V+A_([x,0,z]),f[kp[f].all(1)][:,::-1],wl),V,x,z))
    a=np.linspace(0,2*np.pi,240); ed=np.column_stack([np.cos(a),0*a,np.sin(a)]); w2=R*(1+.05*nz(ed,2.2,k)); q=np.linspace(0,1,5); W=.075; tube(np.column_stack([x+np.cos(a)*w2,0*a-.02,z+np.sin(a)*w2]),.055,rim,8)
    RIN.append((a,w2,x,z))
CAP=[]   # capillary rings around the middle sac with cells
a,w2,x,z=RIN[0]; n=30; cp=F_('cpw',(.86,.40,.36)); U=[]
for i in range(n): U.append((inst(rme),i/n))
_a=np.linspace(0,2*np.pi,300); RC=lambda b:np.interp(b%(2*np.pi),RIN[0][0],RIN[0][1])+.30
tube(np.column_stack([np.cos(_a)*(RC(_a)+.27),0*_a+.02,np.sin(_a)*(RC(_a)+.27)]),.05,rim,8); fl_=np.linspace(0,1,2)
obj(np.stack([np.cos(_a)[:,None]*(RC(_a)[:,None]+A_([-.27,.27])),np.full((300,2),.30),np.sin(_a)[:,None]*(RC(_a)[:,None]+A_([-.27,.27]))],-1).reshape(-1,3),grid(300,2),F_('cpf',(.78,.30,.26),bump=.3))
bright,darkm=F_('rbb',(.62,.012,.010),bump=.2,coat=.1),F_('rbd',(.20,.012,.05),bump=.2,coat=.1)
rb_b,rb_d=rbcd(.23,bright),rbcd(.23,darkm)
def caps(f,ox=1.,v=1/150.):   # cells travel round the wall; they arrive dark and turn bright if there is oxygen
    for o,u in U:
        k=(u+f*v)%1; b=-np.pi*.5-2*np.pi*k; o.data=rb_b if (k>.45 and ox>.5) else rb_d; put(o,(math.cos(b)*RC(b),.02,math.sin(b)*RC(b)),(b*2+u*9,.5*u*6,u*20))
o2,co=O2(.052),CO2(.045); AIR=[(inst(o2),r.uniform(),r.normal(0,1,3),r.uniform(0,6,3)) for _ in range(90)]; CC=[(inst(co),r.uniform(),r.uniform(0,2*np.pi),r.uniform(0,6,3)) for _ in range(26)]
def air(f,amt=1.):
    for i,(o,u,v,rt) in enumerate(AIR):
        k=(f/150.+u)%1; b=2*np.pi*((i*.618)%1); q=min(1.,k*1.35); R=.25+(R0-.35)*q; p=A_([math.cos(b)*R,-.25+.25*math.sin(i),math.sin(b)*R])+.13*np.sin(f*.11+v*5)
        if k>.74: g=(k-.74)/.26; p=A_([math.cos(b),0,math.sin(b)])*(R0+.32*g)
        put(o,p,rt+f*.05,hide=i>amt*len(AIR) or k>.985)
    for i,(o,u,b,rt) in enumerate(CC): k=(f/150.+u)%1; R=R0+.25-(R0-.2)*k; put(o,A_([math.cos(b)*R,-.3,math.sin(b)*R])+.08*np.sin(f*.1+rt),rt+f*.04,hide=i>amt*len(CC))
