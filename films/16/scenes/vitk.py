# clotting factors over the platelet surface (0-180). vitamin K gives three of them claws (10-50), calcium comes (50-80) and they hold (70-104). two without claws touch the surface and float away (90-180)
exec(open(HERE+'/lib.py').read()); r=R3(12); ZM=-1.0; MB=Mem(h=.17,r=.088,col=(.86,.60,.72))
cols=[(.80,.60,.48),(.52,.38,.74),(.32,.62,.36)]; gl=F_('gla',(.95,.80,.34),bump=.2,nscale=6,coat=.4); CL=beads([[0,0,0],[0,0,-.11],[.03,0,-.21],[.09,0,-.29],[.15,0,-.33]],[.075,.07,.065,.055,.04],gl,l=2); vk=glow('vk',(1.,.72,.12),.45); VK=beads([[-.12,0,.05],[.0,0,.0],[.0,0,.13],[.12,0,-.04],[.24,0,.02],[.36,0,-.05],[.48,0,.01],[.60,0,-.05]],[.085,.085,.075,.055,.055,.055,.055,.055],vk,l=2); ca=ball(glow('ca',(.80,.94,1.),.35),3)
def fac(col,sd): e=empty(); e.scale=(.82,)*3; o=inst(blob(F_(f'v{col}',col,bump=.3,nscale=6,coat=.35),13,.46,sd,.55),(0,0,.42),par=e); return e
F1=[(-2.15,-.75,0),(.05,-.95,1),(2.15,-.70,2)]; A1=[]
for k,(x,y,c) in enumerate(F1):
    e=fac(cols[c],20+c); cl=[inst(CL,(.27*math.cos(a),.20*math.sin(a),.02),(0,0,a),1e-3,e) for a in np.arange(5)*2*np.pi/5+.3]; cs=[(.30*math.cos(a),.23*math.sin(a)-.05,-.30) for a in np.arange(5)*2*np.pi/5+.95]; A1.append((e,x,y,cl,[(inst(ca,s=.062),q,r.normal(0,1,3)) for q in cs],[(inst(VK),j,r.normal(0,1,3),r.uniform(0,6,3)) for j in range(3)],k))
F2=[(-1.08,-.30,1,84),(1.10,-.30,2,98),(3.0,1.3,0,90)]; A2=[(fac(cols[c],20+c),x,y,t,r.uniform(-.4,.4,3)) for x,y,c,t in F2]
CF=[(inst(ca,s=.055),r.uniform(-4,4),r.uniform(-1.2,2.),r.uniform(-.5,4.8),r.uniform(0,6,3)) for _ in range(44)]
view=std((.7,-12.2,1.6),(0,0,.55),fs=1.4); fog(5,.3)
def frame(f):
    w=lambda x:.05*math.sin(x*.8+f*.035); MB.go(lambda X,Y:ZM+.05*np.sin(X*.8+f*.035)+0*X)
    for e,x,y,cl,cs,vs,k in A1:
        hi=A_([x*.98,y,2.35+.25*(k%2)]); lo=A_([x,y,ZM+.36+w(x)]); u=ss(f,64+k*5,98+k*5); p=hi*(1-u)+lo*u+A_([0,0,.10*math.sin(f*.06+k*2)*(1-u)]); put(e,p,(0,.10*math.sin(f*.05+k)*(1-u),0)); 
        for j,o in enumerate(cl): o.scale=(max(1e-3,1.15*ss(f,22+k*3+j*4,34+k*3+j*4)),)*3
        for o,q,v in cs: g=ss(f,46+k*4,70+k*4); a=hi+A_([v[0]*1.4,-.2,1.8+abs(v[2])]); put(o,a*(1-g)+(p+A_(q))*g,s=.062)
        for o,j,v,rt in vs: t0=2+k*3+j*9; g=ST(np.clip((f-t0)/22.,0,1)); out=ss(f,t0+26,t0+66); a=A_([p[0]+(-3.6 if v[0]<0 else 3.6),-1.1,p[2]+1.8*v[2]*.5]); b=p+A_([.42*math.cos(2.1*j+.6),-.42,.02+.2*math.sin(2.1*j)]); q=(a*(1-g)+b*g)*(1-out)+(b+A_([(-7 if j%2 else 7),-.4,1.6]))*out; put(o,q,rt+f*.02)
    for i,(e,x,y,t,rt) in enumerate(A2):
        a=A_([x+.2,y,5.9]); lo=A_([x,y,ZM+.20+w(x)]); u=ss(f,t-46,t); v=max(0,f-t-6); b=v*v/(v+22.); q=a*(1-u)+lo*u+A_([.038*b,-.004*b,.034*b+.12*abs(math.sin(v*.16))*math.exp(-v/18.)*(v>0)]); put(e,q,rt*(1-u)+A_([.010*b,.016*b,0]))
    for o,x,y,z,rt in CF: put(o,(x+.3*math.sin(f*.03+rt[0]),y,z+.25*math.cos(f*.035+rt[1])))
