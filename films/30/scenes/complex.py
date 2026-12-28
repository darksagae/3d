# clumps of antibody and antigen settle in the wall of a small vessel; complement calls neutrophils; their enzymes burn the wall and red cells leak out. 0..220
exec(open(HERE+'/lib.py').read()); r=R3(5); ZV=1.35; R0=1.75; T=Tube(x=(-6.2,6.2),z=ZV,y=.0,wall=.30,n=16,Rc=.46,sp=3.2,q=.80,seed=3,m=F_('ti2',(.86,.46,.38),bump=.3,nscale=4,coat=.3)); collagen(60,(-8,8),(1.6,4.8),(-6.6,-.9),4); collagen(20,(-8,8),(-.6,1.6),(-6.4,-1.3),6); collagen(14,(-8,8),(.2,4),(3.8,6.6),7)
# flat lining cells and a layer of muscle in the cut wall
en=ball(F_('enl',(.90,.44,.36),coat=.3),3,b=.05); nu=ball(F_('nu'),2); EN=[]
for s in (-1,1):
    for x in np.arange(-5.8,5.9,.92): o=inst(en,(x,-.04,ZV+s*(R0+.05)),s=(.44,.10,.085)); n_=inst(nu,(x,-.13,ZV+s*(R0+.05)),s=(.13,.05,.05)); EN.append((o,n_,x,s))
mb=ball(F_('smc',(.72,.26,.24),coat=.25),3,b=.06); [inst(mb,(x,-.03,ZV+s*(R0+.235)),s=(.20,.09,.075)) for s in (-1,1) for x in np.arange(-5.9,6,.44)]
Yv=igY(F_('igg',(.92,.74,.20),coat=.3),1.0); agm=blob(F_('icg',(.44,.26,.66),coat=.35),6,.13,2)
def clump(sd): q=R3(sd); e=empty(); [inst(agm,q.normal(0,.12,3),q.uniform(0,6,3),.8,par=e) for _ in range(3)]; [inst(Yv,q.normal(0,.13,3),q.uniform(0,6,3),par=e) for _ in range(9)]; return e
HX=[-2.7,-2.1,-1.5,-.95,-.4,.15,.7,1.25,1.8,2.4,2.9]; CL=[(clump(i),x+r.uniform(-.1,.1),r.uniform(.0,.24),6+7*[3,8,0,6,2,10,4,1,9,5,7][i],r.uniform(0,6)) for i,x in enumerate(HX)]; FC=[(clump(40+i),r.uniform(),r.uniform(-1.1,1.1)) for i in range(5)]
c3=ball(glow('c5a',(1.,.55,.16),.9),2); CA=[(inst(c3),i%11,r.uniform(),r.normal(0,1,3)) for i in range(80)]
NE=[(neutrophil(.80,60+i),x,z,t) for i,(x,z,t) in enumerate(((-1.75,.0,78),(.25,.10,92),(2.15,.0,106)))]
enz=ball(glow('enz',(.98,.92,.30),.7),2); EZ=[(inst(enz),i%3,r.uniform(),r.normal(0,1,3)) for i in range(84)]
bn=ball(F_('burn',(.40,.06,.06),bump=.5,nscale=6,rough=.8,coat=0),3,b=.14,fr=5); BN=[(inst(bn,r=(i,i*2,0)),HX[0]+(HX[-1]-HX[0])*(i+.5)/34,r.uniform(-.03,.28),r.uniform(.09,.19),r.uniform()) for i in range(34)]
me=rbcd(.42); LK=[(inst(me),x,r.uniform(),r.normal(0,1,2),r.uniform(0,6,3)) for x in (-1.2,.8,1.6) for _ in range(9)]
view=std((.4,-13.0,1.3),(0,0,-.1)); bot=ZV-R0
def frame(f):
    a=2*np.pi*f/120; dm=ss(f,128,200); T.set(lambda x:R0-.10*dm*np.exp(-(x/2.6)**2),f*.9,T=46)
    for e,x,dz,t0,rt in CL: k=ss(f,t0-6,t0+34); st=A_([x-5.4,-.35,ZV+.55]); p=st*(1-k)+A_([x,-.24,bot+.08-dz])*k; p[2]+=.45*math.sin(np.pi*k)*(1-k); put(e,p,(rt*(1-k),rt+3*(1-k),0),s=.86*min(1,max(.001,k*12))); hide(e,f<t0-6)
    for i,(e,u,z) in enumerate(FC): x=((u+f/170.)%1)*12-6; put(e,(x,-.4,ZV+z),(f*.02+i,f*.015,0),s=.8)
    for o,i,u,v in CA: g=(f-52-CL[i][3]*.35)/52.-u; q=g%1; put(o,A_([CL[i][1],-.35,bot+.05])+A_([v[0]*.55*q,-.15*q,1.9*q+.2*v[1]*q]),s=.062*min(1,8*q,5*(1-q))+1e-4,hide=g<0)
    for i,(c,x,z,t0) in enumerate(NE): k=ss(f,t0-30,t0+10); roll=x-6.6*(1-k)**1.2; c.at((roll,-.15,bot+.86-.12*k+.9*(1-k)**2-.10*ss(f,t0+10,t0+40)),(0,-(6.6*(1-k))*1.1+.08*math.sin(a+i),0)); fl=ss(f,t0+4,t0+36); c.deform(lambda V:V*A_([1+.16*fl,1,1-.14*fl]))
    for o,i,u,v in EZ: x,t0=NE[i][1],NE[i][3]; g=(f-t0-20)/40.-u; q=g%1; put(o,(x+v[0]*(.20+.32*q),-.42,bot+.35-.80*q+.08*v[2]),s=.055*min(1,8*q,5*(1-q))+1e-4,hide=g<0)
    for o,x,dz,sz,u in BN: g=ss(f,118+44*u,152+44*u); put(o,(x,-.10,bot-dz),s=A_([1.3,.6,.9])*sz*g+1e-4,hide=g<=0)
    for o,x,u,v,rt in LK: g=(f-168)/80.-u*.9; q=min(max(g,0),1); z=(bot+.35)-1.05*min(q/.35,1)-1.7*max(0,q-.35); put(o,(x+v[0]*.5*max(0,q-.3),-.35,z),rt+f*.02,s=min(1,8*q)+1e-4,hide=g<=0)
