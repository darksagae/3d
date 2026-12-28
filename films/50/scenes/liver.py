# liver cells beside their blood channel. 0-70 fasting: sugar goes out; 60-130 insulin says stop; 130-160 insulin gone, sugar again; 146-240 metformin enters and less sugar leaves
exec(open(HERE+'/lib.py').read()); r=R3(5); X0=[-3.0,.05,3.1]; H=[]
for i,x in enumerate(X0): c=Cell(1.62,i+4,mem=F_('hm',(.66,.30,.22),bump=.4,nscale=4),cyt=F_('hc',(.90,.60,.48),rough=.55,bump=.25,coat=.1),nuc=((-.10,.16,.27,.26,0),)+(((.32,.36,.21,.20,0),) if i==1 else ()),gran=((F_('gly',(.98,.92,.80),rough=.4),70,.03,.055),),rough=.03); c.at((x,0,1.75)); H.append(c)
for i,x in enumerate((-4.6,-1.5,1.6,4.6)): c=Cell(1.62,i+14,mem=F_('hm'),cyt=F_('hc'),nuc=((.05,-.10,.27,.26,0),),gran=((F_('gly'),50,.03,.055),),rough=.03); c.at((x,.25,4.55)); H.append(c)
MT=[]
for i,(x,z,a) in enumerate(((-.85,1.15,.6),(.95,1.05,-.5),(.0,2.95,.2),(-1.0,2.35,1.2),(-2.3,1.0,-.4),(-3.1,2.9,.3),(2.5,2.6,.7),(3.1,.9,.1))): m=mito(.36,.17,i); m.location=(x,-.72,z); m.rotation_euler=(0,a,0); MT.append(m)
T=Tube(x=(-6,6),z=-1.55,y=-.35,wall=.10,n=2,Rc=.46,seed=2,sp=3.2,q=.45); T.set(lambda x:1.12+.05*np.sin(x*1.1),0)
gm=glucd(.058); G=[(inst(gm),r.uniform(),r.normal(0,1,3),r.choice(3,p=[.25,.5,.25]),r.uniform(-1,1)) for _ in range(76)]
rc=F_('hir',(.42,.36,.72),coat=.35); RC=[]
for x in (-2.4,-.55,.75,2.6): inst(beads([[-.14,0,-.30],[-.22,0,-.12],[-.10,0,.05],[-.10,0,.25],[.14,0,-.30],[.22,0,-.12],[.10,0,.05],[.10,0,.25]],[.10,.11,.09,.10]*2,rc),(x,-.85,.02)); RC.append(x)
im=insd(.105); I=[(inst(im),RC[i%4] if i<4 else None,r.normal(0,1,3),i) for i in range(13)]
md=blob(glow('met',(.30,.84,.42),.35),4,.13,6); M=[(inst(md),i%8,r.normal(0,1,3),r.uniform()) for i in range(24)]
view=std((.5,-13.0,2.0),(.05,0,.55),fs=2.8)
out=lambda b:1-.90*ss(b,86,100)*(1-ss(b,130,146))-.72*ss(b,172,190)
def frame(f):
    T.set(lambda x:1.12+.05*np.sin(x*1.1),f,T=46)
    for i,(o,u,v,c,x) in enumerate(G):
        k=(f/60.+u)%1; b=f-60*k; on=(i*.618)%1<out(b); a=A_([X0[c]+1.0*x,-.95,1.3+.3*v[2]*.5]); e_=A_([X0[c]+.75*x,-1.0,-1.45+.38*v[0]*.7]); q=ss(k,.08,.62); p=a*(1-q)+e_*q+A_([5.*max(0,k-.45)**1.25,0,0]); put(o,p,v+f*.05,s=ss(k,0,.10)+1e-3,hide=not on)
    for o,x,v,i in I:
        t0=60+i*2.2; u=ss(f,t0,t0+26); w=ss(f,122+i,150+i); s_=A_([-6.6,-1.35,-1.5+.35*v[0]*.8]); t_=A_([x,-1.12,-.38]) if x is not None else A_([-3.+.55*i,-1.4,-1.5+.35*v[1]*.8]); d=A_([6.6,-1.35,-1.55+.3*v[2]*.8]); p=(s_*(1-u)+t_*u)*(1-w)+d*w; put(o,p+.05*np.sin(f*.09+v*3),v,hide=f<t0 or f>151+i)
    for o,i,v,u in M:
        t0=146+14*u; a=ss(f,t0,t0+18); b=ss(f,t0+14,t0+38); m=A_(MT[i].location)+A_([.20*v[0],-.20,.10*v[2]]); q=A_([m[0]*.9,-1.35,-1.45+.3*v[1]*.7]); p=(A_([-6.6-u,-1.35,-1.5])*(1-a)+q*a)*(1-b)+m*b; put(o,p+.03*np.sin(f*.08+v*3),v,hide=f<t0)
