# kidney tubule, first part. 0-60 all sugar is pumped back; 60-140 too much sugar, the rest leaves and pulls water with it; 150-240 calm level, then the gliflozin plugs the pumps
exec(open(HERE+'/lib.py').read()); r=R3(9); ZT=1.35; W=1.55; XC=[-3.88,-2.33,-.78,.78,2.33,3.88]
mem=F_('tm',(.78,.44,.36),bump=.35,nscale=4); cy=F_('tc',(.93,.68,.54),rough=.55,bump=.2,coat=.1); g=np.linspace(-1,1,40); X,Z=np.meshgrid(g,g,indexing='ij'); ed=(1-np.maximum(np.abs(X)**8,np.abs(Z)**8)).clip(0,1)**.4
for i,x in enumerate(XC):   # square cells, cut open
    v,f=ico(5); s_=np.sign(v)*np.abs(v)**.45; s_/=np.abs(s_).max(1)[:,None]**.0; V=s_*A_([.76,.9,1.42]); V[:,1]=np.maximum(V[:,1],-.42); V=V*(1+.012*nz(V,3,i))[:,None]; o=obj(V+[x,0,ZT-1.42],f,cy); o2=obj(V*A_([1.025,.98,1.015])+[x,.06,ZT-1.42],f,mem)
    inst(ball(F_('nu',(.34,.12,.30),bump=.35),4,(.36,.24,.36),b=.03,seed=i),(x-.05,-.40,ZT-2.05))
    for x2,z2,a in ((-.42,-1.05,1.3),(.40,-1.1,1.7),(.42,-2.3,1.5),(-.45,-2.45,1.4)): m=mito(.30,.12,i); m.location=(x+x2,-.50,ZT+z2); m.rotation_euler=(0,a,0)
bv=tubed([[0,0,0],[0,0,.20],[0,0,.36]],.034,F_('bb',(.90,.58,.48),coat=.3),6); BB=[(inst(bv),x,r.uniform(0,6)) for x in np.arange(-4.6,4.65,.088)]; [inst(bv,(x+.04,y,ZT-.06)) for y in (-.1,.3,.7) for x in np.arange(-4.6,4.6,.11)]
pm=F_('sgl',(.18,.44,.70),coat=.35); pd=beads([[s_*x,0,z] for s_ in (-1,1) for x,z in ((.15,.26),(.19,.04),(.16,-.18))],[.115,.12,.115]*2,pm); PX=[x+d for x in XC for d in (-.36,.36)]; PU=[inst(pd,(x,-.62,ZT+.20)) for x in PX]
T=Tube(x=(-6,6),z=-2.95,y=-.35,wall=.09,n=2,Rc=.40,seed=2,sp=3.2,q=.45)
for i,x in enumerate(XC):   # the opposite wall of the tubule
    v,f=ico(5); s_=np.sign(v)*np.abs(v)**.45; V=s_*A_([.76,.9,1.42]); V[:,1]=np.maximum(V[:,1],-.42); V=V*(1+.012*nz(V,3,i+9))[:,None]; obj(V+[x+.4,0,6.35],f,cy); obj(V*A_([1.025,.98,1.015])+[x+.4,.06,6.35],f,mem)
[inst(bv,(x,-.45,4.97),(np.pi,0,0)) for x in np.arange(-4.6,4.65,.088)]
gm=glucd(.062); wm=ball(F_('wat',(.45,.70,.96),rough=.15,coat=.6),2,(.055,.055,.075))
G=[(inst(gm),r.uniform(),r.normal(0,1,3),i%12,r.uniform(),i) for i in range(150)]; WA=[(inst(wm),r.uniform(),r.uniform(-1,1,3),i) for i in range(110)]
dm=blob(F_('gfl',(.96,.36,.10),coat=.4),5,.15,8); D=[(inst(dm),x,r.normal(0,1,3),i) for i,x in enumerate(PX)]
view=std((.5,-13.0,2.2),(.05,0,.65),fs=2.8); load=lambda b:.36+.64*ss(b,50,86)*(1-ss(b,122,150)); blk=lambda b:ss(b,176,192)
def frame(f):
    T.set(lambda x:.62+.03*np.sin(x*1.1),f,T=46)
    for o,x,p in BB: put(o,(x,-.52,ZT-.06),(0,.14*math.sin(f*.10+x*1.3),0))
    for o,u,v,s_,w,i in G:
        k=(f/90.+u)%1; b=f-90*k; pres=(i+.5)/150<load(b); cap_=(i*.618)%1; lt_=(i<54 if True else 0); back=lt_ and blk(b+90*.30)<.5   # only the first 54 can be carried; the rest stay in the urine
        zl=ZT+1.75+.62*v[1]; 
        if back:
            xs=PX[s_]; q=ss(k,.02,.34); z_=ss(k,.34,.44); w_=ss(k,.44,.78); p0=A_([xs-3.4,-.75+.2*v[0]*.4,zl]); p1=A_([xs,-.80,ZT+.62]); p2=A_([xs,-.80,ZT-.12]); p3=A_([xs+.25*v[0],-1.05,-2.95+.22*np.clip(v[2],-1.5,1.5)]); p=p0*(1-q)+p1*q if k<.34 else p1*(1-z_)+p2*z_ if k<.44 else p2*(1-w_)+p3*w_+A_([4.6*max(0,k-.72)**1.0*1.6,-.1*math.sin(np.pi*w_),0]); s=ss(k,0,.05)*(1-ss(k,.95,1))
        else: p=A_([-6.2+12.4*k,-.75+.3*v[0]*.5,zl+.12*math.sin(f*.1+v[2]*3)]); s=1
        put(o,p,v+f*.04,s=s+1e-3,hide=not pres or abs(p[0])>5.6)
    for o,u,v,i in WA:
        k=(f/100.+u)%1; b=f-100*k; lv=.18+.82*max(ss(b,62,96)*(1-ss(b,130,156)),.75*ss(b,184,204)); put(o,(-6.2+12.4*k,-.5+.5*v[0],ZT+1.75+1.15*v[1]+.1*math.sin(f*.09+i)),(0,1.57,0),hide=i>lv*110)
    for o,x,v,i in D: t0=156+(i*5%12); u=ss(f,t0,t0+24); put(o,A_([x-5.5-.3*i%2,-1.0,ZT+2.2+.4*v[1]])*(1-u)+A_([x,-.80,ZT+.50])*u,(f*.05*(1-u)+i,0,0),hide=f<t0)
