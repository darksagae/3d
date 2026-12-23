# neutrophil swallows bacteria, kills them in a bubble. 0..160
r=R3(4); c=neutrophil(2.0,3,rough=.05,feet=(((.86,-.1,.42),.34,.05),((.86,-.1,-.42),.34,.05)))
collagen(80,(-7,7),(1.8,5),(-5.5,5.5),3); B=[(cocci(R=.17),t0,r.uniform(0,6,3),A_([3.3+.5*i%1.3,-.7,(-1)**i*.25*i%1.1-.4])) for i,t0 in enumerate((5,45,85))]; X=[(cocci(R=.17),A_([r.uniform(2.6,4.),r.uniform(-1,1.5),r.uniform(-3.6,3.6)]),r.uniform(0,6,3)) for _ in range(9)]
ab=tubed([[0,0,0],[0,0,.13],[.08,0,.22]],.02,F_('ab',(.92,.74,.20))); 
for e,*_ in B+X:
    for _ in range(12): d=r.normal(0,1,3); d/=np.linalg.norm(d); o=inst(ab,d*A_([.30,.17,.17]),par=e); o.rotation_euler=Vector(d).to_track_quat('Z','Y').to_euler()
bub=ball(F_('phg',(.96,.86,.80),rough=.3,coat=.4),4); BU=[inst(bub) for _ in B]; ros=ball(glow('ros',(1.,.62,.15),1.6),2); RO=[(inst(ros),i,r.normal(0,1,3),r.uniform(0,40)) for i in range(3) for _ in range(16)]; EN=[A_([-.1,-.75,-1.05]),A_([.55,-.75,-.95]),A_([1.15,-.75,-.35])]; view=std((.6,-12.5,.8),(.5,0,0))
def frame(f):
    for i,(e,t0,rt,p0) in enumerate(B):
        u=ss(f,t0,t0+34); m=A_([1.75,-.72,.0]); p=p0+(m-p0)*min(1,u*2) if u<.5 else m+(EN[i]-m)*(2*u-1); k=ss(f,t0+48,t0+75); put(e,p,rt*(1-u),s=1-.72*k); b=ss(f,t0+14,t0+24); put(BU[i],p+A_([0,.10,0]),s=A_([.47,.30,.40])*b+1e-4,hide=b<=0)
    for o,i,v,ph in RO: t0=B[i][1]; k=ss(f,t0+38,t0+44)*(1-ss(f,t0+66,t0+74)); a=(f*.09+ph); put(o,EN[i]+A_([.32*math.sin(a+v[0]*3),-.28,.27*math.cos(a*1.1+v[1]*3)]),s=.032*k+1e-4,hide=k<=0)
    for e,p,rt in X: put(e,p+.08*np.sin(f*.07+rt),rt+f*.01)
    for g in c.G: d=g[1]; put(g[0],d+.03*np.sin(f*.1+g[3]*9))
