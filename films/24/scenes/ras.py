# the growth switch: left, a normal RAS turns on and off again; right, a mutated RAS stays on. 0..240
r=R3(3); view=std((.6,-14.0,1.6),(0,0,-.2)); M=Mem(x=(-5.4,5.5),y=(-1.3,3.4),h=.175,r=.092); ZM=1.35
for o,*_ in M.o: o.location.z+=ZM
rc=F_('rec',(.46,.56,.72),bump=.25,coat=.3); gf=F_('gf',(.93,.72,.26),bump=.2,coat=.4); off=F_('roff',(.52,.56,.54),bump=.25,coat=.3); on_=glow('ron',(.35,1.,.45),1.1); mut=F_('rmut',(.92,.16,.12),bump=.1,coat=.4); sg=ball(glow('sig',(.45,1.,.45),1.2),2); gdp=F_('gdp',(.60,.52,.44)); gtp=glow('gtp',(1.,.85,.30),1.2)
def half(sd): return beads([[sd*.62,0,2.35],[sd*.42,0,2.0],[sd*.30,0,1.62],[sd*.27,0,1.25],[sd*.26,0,.85],[sd*.24,0,.45],[sd*.22,0,.10],[sd*.22,0,-.25],[sd*.22,0,-.60],[sd*.26,0,-1.0],[sd*.30,0,-1.38],[sd*.12,.1,1.7],[sd*.45,.1,-1.2]],[.34,.36,.33,.28,.24,.17,.15,.15,.15,.30,.30,.24,.22],rc,l=3)
RE=[]; bl=blob(off,11,.40,5,sp=.6,l=4); bg=blob(on_,11,.402,5,sp=.6,l=4)
for k,x in enumerate((-1.65,1.65)): RE.append((x,inst(half(-1)),inst(half(1)),inst(ball(gf,3,(.30,.26,.30),b=.12)),inst(bl),inst(bg),inst(ball(gdp,2),s=.14),inst(ball(gtp,2),s=.15),inst(ball(mut,3),s=.17),[(inst(sg),r.uniform(-.6,.6),r.uniform(-.4,.3),r.uniform(0,6)) for _ in range(44)]))
nm=F_('nuc',(.46,.26,.52),bump=.35,nscale=4,coat=.2); v,f_=ico(5); inst(data(v*A_([4.6,3.2,1.9])*(1+.02*nz(v,4,2))[:,None],f_,nm),(0,1.9,-5.35)); lt=[inst(ball(see('nl%d'%i,(.45,1.,.45),.0),3)) for i in range(0)]
cy=[(inst(blob(F_('cy%d'%(i%3),((.50,.36,.40),(.40,.36,.46),(.52,.42,.34))[i%3],bump=.2),6,.20,i%7,l=2)),A_([r.uniform(-4.5,4.5),r.uniform(.9,3.4),r.uniform(-3.4,.3)]),r.uniform(0,6,3)) for i in range(60)]
pores=[inst(ball(F_('por',(.72,.52,.70)),2,(1,.5,1)),(x,-.98+.18*abs(x)*.6,-4.5-.10*x*x*.5),(.5,0,0),s=.15) for x in ()]
gn=[(inst(ball(glow('gene',(.40,1.,.40),.9),3)),x) for x in (-1.65,1.65)]
def frame(f):
    for o,p,rt in cy: put(o,p+.10*np.sin(f*.04+rt),rt+f*.008)
    for k,(x,a,b,g,o0,o1,d,t,m,S) in enumerate(RE):
        t0=8; bind=ss(f,t0,t0+30); go=ss(f,96,126); pair=ss(f,30,48)*(1-ss(f,100,120)); wide=.42*(1-pair); put(a,(x-wide*.5-.05,.05,ZM)); put(b,(x+wide*.5+.05,.05,ZM)); put(g,(x+(1.0 if k==0 else -1.0)*((1-bind)*1.6+go*1.8),-.12,ZM+2.45+3.6*(1-bind)+4.2*go+.05*math.sin(f*.1)),(f*.02,0,0))
        on=ss(f,48,60)*(1-(ss(f,92,106) if k==0 else 0)); p=A_([x+(.95 if k else -.95)*1.,-.35,ZM-.98+.05*math.sin(f*.09+k)]); put(o0,p,s=1.); put(o1,p+A_([0,0,0]),s=max(1e-3,.6+.42*on),hide=on<=.02)
        put(d,p+A_([.05,-.56,-.05])+A_([-.3,-.5,-1.2])*ss(f,46,60),s=.14*(1-ss(f,50,62))+1e-3,hide=f>=62) 
        q=ss(f,44,58); q2=0 if k else ss(f,92,106); put(t,p+A_([.05,-.60,-.05])+A_([.8,-.3,-1.6])*(1-q)+A_([.4,-.2,-1.4])*q2,s=.15*q*(1-q2)+1e-3,hide=q<=0 or q2>=1)
        put(m,p+A_([-.30,-.42,.24]),hide=k==0,s=.17)
        for j,(o,dx,dy,ph) in enumerate(S):
            per=52.; t_=f-60-j*per/44.; n=math.floor(t_/per) if t_>=0 else -1; u=(t_/per)%1; born=f-u*per; ok=t_>=0 and born>=58 and (k==1 or born<98); xx=p[0]+(x-p[0])*u+dx*(.3+u)+.12*math.sin(f*.12+ph); put(o,(xx,-.45+dy-.2*u,p[2]-.45-4.35*u),s=.062*min(1,8*u,8*(1-u))+1e-3,hide=not ok)
        gl=ss(f,104,120)*(1-ss(f,140,158)) if k==0 else ss(f,104,120)*(.85+.15*math.sin(f*.35)); put(gn[k][0],(x,-1.15,-4.95),s=(.42*gl+1e-3,.12*gl+1e-3,.20*gl+1e-3),hide=gl<=.01)
