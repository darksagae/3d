# under the lining: gliadin (gold) passes in (0-50), transglutaminase (blue) changes it (45-80), the immune cell holds it up (80-112), a T cell reads it (105-140), killer cells climb into the lining and lining cells die (140-230), a plasma cell sends antibodies (160-240). 0..240
exec(open(HERE+'/lib.py').read()); r=R3(5); view=std((.4,-14.2,1.7),(0,0,-.5),fs=3.); W=1.18; ZE=1.75
em,ec,eu,mt=F_('em',(.72,.36,.32),bump=.3),F_('ec',(.94,.68,.60),rough=.5,bump=.35,nscale=5,mottled=.2),F_('eu',(.36,.13,.40),bump=.3,mottled=.3),F_('mit',(.56,.20,.18)); mv=tubedr([[0,0,-.03],[0,0,.14],[0,0,.26],[0,0,.285]],[.040,.040,.036,.014],F_('mvi',(.94,.68,.58),coat=.35),7)
def column(sd):   # a rounded pillar cell, cut face forward
    v,f=ico(5); p=6.; w=v/(np.abs(v)**p).sum(1)[:,None]**(1/p); return v,f,w*A_([W*.485,.62,1.22])*(1+.012*nz(v,3,sd))[:,None]
EP=[]
for i in range(-5,6):
    for j in (0,1):
        v,f,w=column(i+9); e=empty((i*W+(j*.5)*W,j*1.3-.55,ZE)); b=inst(data(w,f,ec),par=e); n=inst(ball(eu,4,(.36,.22,.44),b=.04,seed=i+9),(0,-.52,-.42),par=e); g=[inst(ball(mt,2,(.6,.6,1.2)),(r.uniform(-.36,.36),-.60,z_),par=e,s=.055) for z_ in np.linspace(-.05,.85,7)] if j==0 else []
        m=[inst(mv,(x,y,1.19),par=e) for x in np.arange(-.50,.51,.11) for y in np.arange(-.55,.5,.13)]; EP.append((e,i,j,m))
DIE={(0,0):(150,196),(-2,0):(172,214),(2,0):(182,222),(1,1):(190,226)}
bg=F_('lp',(.50,.18,.17),rough=.7,bump=.4,nscale=1.6,mottled=.35); X=np.linspace(-9,9,60); obj(np.vstack([np.column_stack([X,0*X+4.4,0*X+1.2]),np.column_stack([X,0*X+4.4,0*X-14])]),A_([[i,i+60,i+61,i+1] for i in range(59)]),bg); fb=F_('fib',(.78,.54,.46),bump=.3)
for i in range(26): x=r.uniform(-5,5); z=r.uniform(-7,.0); y=r.uniform(1.2,3.6); u=np.linspace(-1,1,30); tube(np.column_stack([x+u*1.5,y+.2*np.sin(u*3+i),z+.28*np.sin(u*3.4+i)]),.035,fb,7)
# gliadin pieces, one bead is changed by the enzyme
gm=F_('glia',(.93,.74,.30),coat=.45,bump=.15); PEP=np.column_stack([np.linspace(-.36,.36,9),0*np.arange(9),.06*np.cos(np.arange(9)*np.pi)]); GP=[]
gn=beads(PEP[[0,1,2,3,5,6,7,8]],.066,gm,l=2); gq=ball(gm,2); gd=ball(glow('dea',(.98,.34,.20),.3),2)
for i in range(9): e=empty(); inst(gn,par=e); a=inst(gq,PEP[4],par=e,s=.07); b=inst(gd,PEP[4],par=e,s=.085); GP.append((e,a,b,r.uniform(0,6)))
tg=Jaw(F_('ttg',(.30,.50,.82),bump=.3,nscale=6,coat=.35),.52,4)
AP=Cell(1.12,12,mem=F_('apm',(.70,.52,.30),bump=.35),cyt=F_('apc',(.90,.74,.50),rough=.55,bump=.35,nscale=6,mottled=.25),nuc=((.0,-.15,.36,.30,.2),),gran=((F_('apg',(.60,.36,.30)),18,.04,.08),),feet=(((.55,-.1,.85),.42,.05),((-.85,0,.4),.45,.05),((-.6,0,-.8),.40,.05),((.8,0,-.55),.36,.05)),l=5); APp=A_([-1.15,-.6,-1.75]); AP.at(APp)
hl=F_('dq',(.40,.68,.56),bump=.25,coat=.4); HL=empty(tuple(APp+A_([.80,-.45,.98]))); HL.rotation_euler=(0,.62,0); inst(beads(A_([[0,0,-.12],[0,0,.08],[-.15,0,.22],[.15,0,.22],[-.27,0,.38],[.27,0,.38]]),[.09,.09,.11,.11,.10,.10],hl),par=HL); HP=APp+A_([.80,-.45,.98])+rot(Euler((0,.62,0)))@A_([0,-.03,.42])
TC=lymphocyte(.70,5,col=(.44,.60,.82)); KL=[lymphocyte(.50,20+i,col=(.40,.52,.78),gran=((F_('lyt',(.70,.16,.28)),9,.05,.08),)) for i in range(4)]; PL=plasma(.78,7); 
sg=ball(glow('cyt',(.98,.52,.16),.5),2); SG=[(inst(sg),r.uniform(0,6.28),r.uniform(),r.uniform(0,6)) for _ in range(40)]
ab=beads(A_([[0,0,-.95],[0,0,-.62],[0,0,-.30],[0,0,0],[-.22,0,.24],[-.42,0,.50],[-.60,0,.76],[.22,0,.24],[.42,0,.50],[.60,0,.76]])*.21,A_([.20,.20,.18,.17,.17,.17,.19,.17,.17,.19])*.24,F_('ab',(.36,.62,.90),bump=.25,coat=.4),l=2); AB=[(inst(ab),r.uniform(0,6.28),r.uniform(),r.uniform(0,6,3)) for _ in range(34)]
KT=[(0,A_([3.6,-.9,-2.6]),146),(-2,A_([-3.8,-.9,-3.4]),158),(2,A_([4.2,-.9,-3.6]),168),(1,A_([.6,-1.3,-4.6]),176)]
def frame(f):
    for e,i,j,m in EP:
        d=DIE.get((i,j)); k=ss(f,*d) if d else 0; ml=ss(f,150+9*abs(i),200+7*abs(i)); e.scale=(1-.62*k,1-.4*k,1-.70*k); e.rotation_euler=(0,.5*k,0); e.location=(i*W+(j*.5)*W,j*1.3-.55-.3*k,ZE+.95*k)
        for o in m: o.scale=(1,1,1-.65*ml)
    tp=A_([.95,-.9,-.35])
    for i,(e,a,b,ph) in enumerate(GP):
        x0=(-2.4,.62,2.5,-1.6,1.7,-3.0,3.0,.1,-.7)[i]; t0=i*5 if i!=1 else 2; s0=A_([x0,-.75,4.3]); gx=(round(x0/W-.5)+.5)*W; s1=A_([gx,-1.32,3.1]); s2=A_([gx,-1.32,.35]); s3=tp+A_([-.02,-.10,0]) if i==1 else A_([gx*1.05,-1.0,-.5-.45*(i%4)])
        u=ss(f,t0,t0+20); v_=ss(f,t0+16,t0+44); w=ss(f,t0+42,t0+58); p=s0*(1-u)+s1*u; p=p*(1-v_)+s2*v_; p=p*(1-w)+s3*w; ch=0
        if i==1: h=ss(f,84,108); p=p*(1-h)+(HP+A_([0,-.05,0]))*h; ch=ss(f,66,74); ang=.62*h
        else: p=p+.12*A_([math.sin(f*.05+ph),0,math.cos(f*.04+ph)])*w; ang=.5*math.sin(f*.03+ph)
        put(e,p,(0,(1-w)*1.57*ss(f,t0+4,t0+18)*(1-ss(f,t0+42,t0+56))+ang,0),s=1.25); a.hide_render=ch>.5; b.hide_render=ch<=.02; b.scale=(.085*max(ch,.01),)*3
    a=ss(f,40,62); o=ss(f,78,100); tg.at(A_([3.8,-.9,-1.0])*(1-a)+(tp+A_([.26,.02,.02]))*a+A_([1.5,.3,-.5])*o,(0,math.pi+.0,0),ss(f,60,68)*(1-ss(f,74,82)))
    AP.at(APp,(0,.03*math.sin(f*.06),0)); a=ss(f,98,124); act=ss(f,126,150); tt=HP+A_([.46,-.0,.58]); TC.at(A_([4.2,-.9,.6])*(1-a)+tt*a+A_([0,0,.02*math.sin(f*.2)]),(0,1.6*(1-a),0),1+.16*act)
    for o,b_,u,ph in SG: k=(f-134-60*u)/34.; m=min(max(k,0),1); put(o,tt+A_([math.cos(b_),-.2,math.sin(b_)])*(.7+1.7*m),s=.048*math.sin(np.pi*m)+1e-4,hide=k<=0 or k>=1)
    for c,(ix,p0,t0) in zip(KL,KT):
        a=ss(f,t0-26,t0); b_=ss(f,t0-4,t0+30); xg=(ix+.5)*W; p1=A_([xg,-1.25,-.35]); p2=A_([xg,-1.35,ZE-.25]); sq=math.sin(np.pi*min(1,b_*1.0))*.30+.24*b_; c.deform(lambda V:V*A_([1-sq,1,1+sq*.9])); c.at((p0*(1-a)+p1*a)*(1-b_)+p2*b_,(0,(1-a)*1.5,0))
    a=ss(f,140,172); PL.at(A_([4.6,-.7,-3.2])*(1-a)+A_([1.75,-.7,-3.05])*a,(0,(1-a),0)); pc=A_([1.75,-.9,-3.05])
    for o,b_,u,rt in AB: k=(f-172-58*u)/46.; m=min(max(k,0),1); d=A_([math.cos(b_),-.25,math.sin(b_)*.9+.25]); put(o,pc+d*(.7+2.9*m),rt+m*1.5,s=min(1,5*m)*(1-.0*m)+1e-3,hide=k<=0)
