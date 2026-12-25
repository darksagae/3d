# a macrophage takes in old red cells (0-70) and breaks them; then close to one ring that held the iron: iron leaves (112-130), the ring opens (130-160): red, green, yellow (150-200). 0..220
exec(open(HERE+'/lib.py').read()); r=R3(4); view=std((.3,-13.2,1.2),(0,0,-.35),fs=2.6)
M_=macrophage(2.35,7,gran=((F_('mg',(.52,.30,.50)),18,.03,.06),(F_('fe',(.62,.30,.10)),16,.018,.03)),nuc=((-.42,.30,.34,.27,.5),)); MP=A_([.15,0,.25]); M_.at(MP); me=rbcd(.62); old=ball(F_('osph',(.40,.02,.02),bump=.35,nscale=7,mottled=.35),4,(1,.8,1),b=.06,fr=3)
rb=[]; 
for i,(x0,z0,xe,ze,t0) in enumerate(((-4.4,3.6,-1.15,-.75,0),(4.6,2.4,1.05,-.10,10),(3.6,-4.8,.35,-1.15,20))): rb.append((inst(me),A_([x0,-1.0,z0]),A_([xe,-.95,ze])+MP*A_([1,0,1]),t0,inst(see('vac',(.86,.62,.72),.30,rough=.2,coat=.6) and data(ico(4)[0],ico(4)[1],see('vac',(.86,.62,.72),.30,rough=.2,coat=.6)))))
bg=LoopRed(10,(-11,11),(4.5,9),(-7,7),1.0,220,6)
hb=ball(F_('hbb',(.62,.06,.05),coat=.4),2); HB=[(inst(hb),i%3,d*r.uniform(.2,1)**.4,r.uniform(),r.normal(0,1,3)) for i,d in enumerate(fib(150))]
# the ring: four small five-sided rings around iron
RC=rb[1][2]+A_([0,-.62,0]); S=.15; hm=F_('haem',(.66,.05,.05),coat=.5,bump=.1); RG=[]; pv=5*4
link=ball(hm,2); LK=[]
NB=28   # beads of the big ring, pyrroles as side beads
for i in range(NB): LK.append((inst(link),i/NB,0))
for q in range(4):
    for k in range(3): LK.append((inst(link),(q+.5)/4+(k-1)*.036,1+(k==1)*.35))
    LK.append((inst(link),(q+.5)/4,2.1))
fe=inst(ball(glow('iron',(.98,.50,.14),.35),3)); al=inst(albumin(.42)); 
def frame(f):
    bg.go(f); cu=ss(f,84,112); L0=A_([.3,-13.2,1.2]); T0=A_([0,0,-.35]); L1=RC+A_([.02,-2.6,.05]); T1=RC+A_([0,.3,-.11]); view(tuple(L0*(1-cu)+L1*cu),tuple(T0*(1-cu)+T1*cu))
    wob=.02*math.sin(f*.09); feet=[ss(f,t0+6,t0+30)*(1-ss(f,t0+34,t0+56)) for *_,t0,_ in rb]; dirs=[(p1-MP)/np.linalg.norm((p1-MP)*A_([1,0,1])) for _,p0,p1,t0,_ in rb]
    def fn(V):
        d=V/(np.linalg.norm(V,axis=1)[:,None]+1e-9); a=sum(k*.34*np.exp(-((d-A_([e[0],0,e[2]]))**2).sum(1)/.16) for k,e in zip(feet,dirs)); return V*(1+a+wob*np.sin(V[:,2]*2))[:,None]
    M_.deform(fn)
    for (o,p0,p1,t0,vc) in rb:
        a=ss(f,t0,t0+30); b=ss(f,t0+30,t0+58); rim=MP+dirs[[x is o for x,*_ in rb].index(True)]*3.0*A_([1,0,1])+A_([0,-1.0,0]); p=(p0*(1-a)+rim*a)*(1-b)+p1*b; dg=ss(f,t0+54,t0+84); put(o,p,(.9+.2*math.sin(t0),.02*f,.5),s=(1-.45*b)*(1-dg)+1e-3,hide=dg>=.98); put(vc,p,s=.50*ss(f,t0+30,t0+44)*(1-.0*dg)+1e-3,hide=f<t0+30)
    for o,i,d,u,n in HB:
        _,p0,p1,t0,_=rb[i]; k=ss(f,t0+52+18*u,t0+76+18*u); far=1-ss(f,86,108) if i==1 else 1; put(o,p1+d*.40*(.5+.5*k)+.02*n*math.sin(f*.1+u*6)+A_([0,-.05,0]),s=.055*k*far*(1-.25*u)+1e-4,hide=k*far<=.02)
    g=ss(f,96,110); op=ss(f,130,160); c1=ss(f,142,166); c2=ss(f,178,202); ramp(hm,mixc(mixc((.66,.05,.05),(.16,.46,.20),c1),(.95,.74,.10),c2),.15); th0=np.pi/2; w=.05*math.sin(f*.07)
    for o,u,h in LK:
        uu=u if u<=1 else u-1; gap=op*1.5; th=th0+gap*.35+(uu)*(2*np.pi-gap*.7*1); R=.40*(1+.30*h*.62+(.0)); R_=R*(1+.10*op); y=.05*op*math.sin(3*th); x,z=R_*math.cos(th),R_*math.sin(th); x2=(uu-.5)*2.0*-1; z2=.12*math.sin(uu*19)+.14*h*.62*(1); q=ss(f,174,206)*.75; X=x*(1-q)+x2*.42*q*1.5; Z=z*(1-q)+(z2-.05)*q; put(o,RC+A_([X*math.cos(w),y-.02,Z]),s=(.052 if h==0 else .046)*g+1e-4,hide=g<=.02)
    il=ss(f,112,134); put(fe,RC+A_([.85*il,-.10*il,.55*il]),s=.115*g*(1-ss(f,130,142))+1e-4,hide=g<=.02 or f>142)
    a=ss(f,190,218); put(al,RC+A_([.9,-.05,-1.0])*(1-a)+A_([.05,.12,-.34])*a,(0,.6*(1-a),0),s=.95*ss(f,188,194)+1e-4,hide=f<188)
