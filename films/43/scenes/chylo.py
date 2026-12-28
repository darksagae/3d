# three tall lining cells. Fat pieces enter through the brush (0-60), become fat drops in the cell (40-110), get a protein coat (100-140), leave below and go into the pale lymph vessel, not into the blood vessel (140-220). 0..220
exec(open(HERE+'/lib.py').read()); r=R3(5); view=std((.4,-13.6,1.6),(0,0,-.55),fs=3.); W=2.35; ZT=2.75; ZB=-1.35
def cb(z,s): return (s-.5)*W+W*.5+.06*np.sin(z*2+s*2)
def colf(x,z,d):
    c=np.tile(A_([.93,.66,.57]),(len(x),1))*(1+.05*nz(np.column_stack([x,z]),2.5,3)+.03*nz(np.column_stack([x,z]),9,5))[:,None]; bx=(x-.06*np.sin(z*2)+W/2)%W; e=np.minimum(bx,W-bx); c=paint(c,np.exp(-(e/.045)**2),(.62,.26,.26)); c=paint(c,np.exp(-((z-ZB)/.05)**2),(.62,.26,.26)); c=paint(c,np.exp(-(d/.05)**2),(.98,.80,.70)); er=np.exp(-((z-.62-.25*np.sin(x*2.7))/.75)**2)*(np.sin(z*34+2.6*np.sin(x*4.2)+1.3*np.sin(x*9+z*3))>.35); return paint(c,er*.55*(e>.14),(.70,.42,.60))
top=lambda x,y:ZT+.05*np.cos((x)*2*np.pi/W)+.03*np.cos(y*2); section((-6,6),top,ZB,colf,y=-1.3,back=3.6,topcol=(.93,.64,.55))
mv=tubedr([[0,0,-.05],[0,0,.25],[0,0,.50],[0,0,.55]],[.062,.062,.058,.022],F_('mvi',(.94,.68,.58),coat=.35),8)
for x in np.arange(-5.6,5.7,.155):
    for y in np.arange(-1.24,2.4,.155): inst(mv,(x+r.normal(0,.012),y+r.normal(0,.012),top(x,y)),(r.normal(0,.05),r.normal(0,.05),0))
nu=F_('nuc',(.34,.12,.38),bump=.35,nscale=6,mottled=.3)
for i in (-1,0,1): inst(ball(nu,4,(.62,.30,.46),b=.03,seed=i+3),(i*W+.05,-1.30,-.62))
# tissue below with two vessels cut open
bm=F_('lp',(.62,.24,.22),rough=.55,bump=.45,nscale=2.4,mottled=.35); X=np.linspace(-6,6,160); obj(np.vstack([np.column_stack([X,0*X+.9,0*X+ZB]),np.column_stack([X,0*X+.9,0*X-8])]),A_([[i,i+160,i+161,i+1] for i in range(159)]),bm); tube(np.column_stack([X,0*X-1.25,ZB-.10+.03*np.sin(X*3)]),.06,F_('bmm',(.84,.66,.52)),8)
fbm=F_('fib',(.80,.56,.48),bump=.3)
for i in range(16): x=r.uniform(-4,4); z=r.uniform(-7,-1.8); u=np.linspace(-1,1,30); tube(np.column_stack([x+u*1.1,.5+.2*np.sin(u*3+i),z+.2*np.sin(u*4+i)]),.03,fbm,7)
lw,li=F_('lyw',(.90,.86,.62),bump=.25,coat=.35),F_('lyi',(.96,.92,.74),bump=.25,coat=.3); TL=Tube(x=(-7,7),z=-3.55,y=-.55,wall=.09,m=li,m2=lw); TL.set(lambda x:.66+.05*np.sin(x*1.4))
TB=Tube(x=(-7,7),z=-5.35,y=-.55,wall=.10,n=2,Rc=.34,seed=3,sp=1.9,q=.35); cap=lambda x:.62+0*x
fm=FATm(); q_=R3(9); FA=[(inst(tubed(np.column_stack([np.linspace(-.17,.17,12),0*np.linspace(0,1,12),.03*np.sin(np.linspace(0,9,12))]),.034,fm,7)),q_.uniform(-3.0,3.0),q_.uniform(),q_.uniform(0,6)) for _ in range(90)]
NC=11; CH=[]; pr=F_('apo',(.28,.50,.80),bump=.2,coat=.4); pb=ball(pr,2)
for i in range(NC):
    e=empty(); o=inst(ball(fm,4),par=e,s=.21); P=[(inst(pb,par=e),d) for d in fib(26)]; cx=((i*7)%3-1)*W+q_.uniform(-.62,.62); CH.append((e,P,cx,i/NC,q_.uniform(0,6),.40+1.35*((i*5)%NC)/NC))
SM=[(inst(ball(fm,2)),i%NC,q_.normal(0,1,3),q_.uniform()) for i in range(88)]
def frame(f):
    TB.set(cap,f)
    for o,x,u,ph in FA:
        t=(f+34-86*u)/52.; k=min(max(t,0),1); z=5.0-3.4*k; put(o,(x+.18*math.sin(ph+5*k),-1.52-.25*(1-k),z),(ph,ph+3*k,0),s=min(1,8*k,6*(1-k))+1e-3,hide=t<=0 or t>=1)
    pos=[]
    for e,P,cx,u,ph,z1 in CH:
        t0=34+42*u; g=ss(f,t0,t0+34); ct=ss(f,t0+42,t0+68); ex=ss(f,t0+70,t0+104); go=max(0,f-(t0+100)); go=go*sm(go/12.) if go<12 else go
        c=A_([cx,-1.50,z1]); by=A_([cx+(.62 if abs((cx+W/2)%W-W/2)<.5 else 0)*(1 if (cx+W/2)%W>W/2 else -1),-1.55,-.55]); en=A_([cx+.1,-1.02,-3.55+.24*math.sin(ph)]); m=ex; p=(1-m)**2*c+2*m*(1-m)*by+m*m*en if ex<1 else en; p=p+A_([.026*go,0,.04*math.sin(f*.12+ph)*ex]); pos.append((c,g,p)); put(e,p,(0,ph+.02*f*ex,0),s=max(g,1e-3)); hide(e,g<=.01)
        for o,d in P: o.location=tuple(d*(.215+.9*(1-ct)*(.3+.7*abs(d[0])))); o.scale=(.055*max(ct,1e-3),)*3; o.hide_render=ct<=.02
    for o,i,n,u in SM:
        c,g,p=pos[i]; t0=34+42*CH[i][3]; k=ss(f,t0-14+16*u,t0+10+18*u); put(o,(c+A_([n[0]*.42,-.02,.55+abs(n[2])*.35]))*(1-k)+c*k,s=.055*ss(f,t0-20,t0-8)+1e-4,hide=k>=.99 or f<t0-20)
