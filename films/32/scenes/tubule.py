# a tubule of the new kidney cut lengthwise, a small vessel above it. MODE=acute: T cells leave the vessel, push in between the tubule cells and kill them. MODE=heal: steroid comes, the T cells die, new cells close the wall. 0..220
exec(open(HERE+'/lib.py').read()); HL=os.environ.get('MODE','acute')=='heal'; r=R3(5); ZC=-1.35; HW=1.12; W=.80; H=1.28; NX=5
E=[]; bs=empty
for s in (-1,1):
    for i in range(-NX,NX+1): e=epcell(W,H,'ent',abs(i*3+7*s+20)); x=i*W+(.4 if s>0 else 0); E.append((e,x,s,i))
for j in (1,2):
    for s in (-1,1):
        for i in range(-NX,NX+1): e=epcell(W,H,'ent',abs(i+j*9+s)); put(e,(i*W+.4*(j%2),-.95+j*.98,ZC+s*(HW+H-.12*j)),(0,0 if s<0 else np.pi,0))
bm=F_('bmm',(.90,.80,.62),rough=.5); [tube(np.column_stack([np.linspace(-6,6,50),0*np.linspace(0,1,50)+y,ZC+s*(HW+H+.06)+.03*np.sin(np.linspace(0,20,50)+y)]),.055,bm,7) for y in np.arange(-1.0,1.7,.10) for s in (-1,1)]
TV=Tube(x=(-6,6),z=3.05,y=-.05,wall=.11,n=12,Rc=.36,sp=2.5,q=.62,m=F_('ti3',(.88,.44,.36),bump=.3,coat=.3)); collagen(40,(-8,8),(1.0,4.2),(1.5,6.4),4); collagen(22,(-8,8),(1.0,4),(-6.6,-4.2),6)
rm_=beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],glow('rec',(.98,.78,.20),.35),l=2); RT=.40; TC=[]
# doors between the cells: upper wall between i and i+1, lower wall reached round the side is left alone
GAP=[(-2.40,0),(-.80,1),(.80,2),(2.40,3),(0.0,4),(-1.60,5),(1.60,6)]
for k,(x,j) in enumerate(GAP+[(-3.0,7),(3.1,8),(-.45,9),(1.25,10)]): c=lymphocyte(RT,20+k,col=(.40,.58,.80),l=4); [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*RT,(0,np.pi/2-a,0),.42,par=c.e) for a in np.arange(10)*2*np.pi/10]; TC.append((c,x,k<7,10+13*j if k<7 else 40+9*(j-7),r.uniform(0,6)))
MA=[(macrophage(.62,3+i,l=4),x,z,t) for i,(x,z,t) in enumerate(((-3.3,1.62,70),(2.05,1.72,96)))]
gz=ball(glow('gzm',(.98,.34,.22),.7),2); GZ=[(inst(gz),i%7,r.uniform(),r.normal(0,1,3),r.choice([-1,1])) for i in range(84)]
wat=ball(see('wat',(.98,.88,.52),.45,rough=.06,coat=.8),2); WA=[(inst(wat),r.uniform(),r.uniform(-.75,.75),r.uniform(-.8,.2),r.uniform(.045,.08)) for _ in range(54)]
bb=ball(F_('epcent'),2,b=.08); BB=[(inst(bb),k,r.uniform(0,6.28),r.uniform(.09,.17),r.uniform(.3,1.)) for k in range(6) for _ in range(9)]
st_=beads([[0,0,0],[.09,0,.02],[.17,0,.07],[.25,0,.03]],[.055,.055,.055,.045],glow('ster',(.42,.92,.98),.4),l=2); ST=[(inst(st_),r.uniform(-3.4,3.4),r.uniform(1.0,3.2),r.uniform(),r.uniform(0,6,3)) for _ in range(46)] if HL else []
DEAD={-3:0,-1:1,0:2,1:3,2:4,-2:5}     # upper wall cells that die: index i -> order
view=std((.5,-13.0,1.3),(0,0,-.05))
def prog(f): return (1-ss(f,40,130)) if HL else None
def frame(f):
    a=2*np.pi*f/120; TV.set(lambda x:.62+.02*np.sin(x*1.5),f,T=40); swl=(1-ss(f,60,170)) if HL else ss(f,40,130)
    # how far each door is pushed open
    op={}
    for c,x,go,t0,ph in TC[:7]:
        q=(1-ss(f,50+.35*t0,90+.35*t0)) if HL else ss(f,t0+34,t0+66); op[x]=q
    for e,x,s,i in E:
        dx=0.; sq=1.
        if s>0:
            for gx,q in op.items(): d=x-gx; dx+=.17*q*np.sign(d)*math.exp(-(abs(d)-.4)/.55)
            L=op.get(round(x-.4,2),0); R_=op.get(round(x+.4,2),0); sq=1-.20*(L+R_)/1.0
            if i in DEAD: t=108+12*DEAD[i]; dd=ss(f,t,t+34) if not HL else 1-ss(f,96+11*DEAD[i],150+11*DEAD[i]); 
            else: dd=0
            fall=dd*1.0; put(e,(x+dx*.0+0,-1.05,ZC+(HW+H)-.05*fall),(0,np.pi,0),A_([sq*(1-.25*fall),1,1-.72*fall])); hide(e,False)
        else: put(e,(x,-1.05,ZC-(HW+H)),(0,0,0),1.)
    for (c,x,go,t0,ph) in TC:
        w=.05*A_([math.sin(a+ph),0,math.cos(a+ph)])
        if go:
            if not HL: q0=ss(f,t0-10,t0+16); q1=ss(f,t0+30,t0+70); p=A_([x-2.6*(1-ss(f,t0-26,t0)),-.62,3.05]); p=p*(1-q0)+A_([x+.05,-.95,ZC+HW+H+.52])*q0; p=p*(1-q1)+A_([x,-1.22,ZC+HW+H*.60])*q1; sc=1.; h=f<t0-26; tw=q1
            else: d=ss(f,40+.6*t0,84+.6*t0); p=A_([x,-1.22,ZC+HW+H*.60+.3*d]); sc=1-.55*d-.44*ss(f,70+.6*t0,100+.6*t0); h=f>100+.6*t0; tw=1
            c.at(p+w*.5,(0,.15*math.sin(a+ph),0),sc=max(sc,.01)); c.deform(lambda V:V*A_([1-.22*tw,1,1+.16*tw])); hide(c.e,h)
        else:
            z=1.95+.35*math.sin(ph*3); 
            if not HL: q0=ss(f,t0-10,t0+30); p=A_([x-2.2*(1-ss(f,t0-30,t0-4)),-.62,3.05])*(1-q0)+A_([x,-.75,z])*q0; h=f<t0-30; sc=1.
            else: q0=ss(f,60+4*ph,130+4*ph); p=A_([x,-.75,z])+A_([.8*q0,0,1.2*q0]); sc=1-.98*ss(f,100+4*ph,132+4*ph); h=sc<.03
            c.at(p+w,(0,.2*math.sin(a+ph),0),sc=max(sc,.01)); hide(c.e,h)
    for c,x,z,t0 in MA: k=ss(f,t0-30,t0+20) if not HL else 1-ss(f,90,170); c.at((x+(3. if x>0 else -3.)*(1-k),.1,z+.03*math.sin(a+x)),(0,.1*math.sin(a),0)); hide(c.e,k<.02)
    for o,k,u,v,s in GZ:
        c,x,go,t0,ph=TC[k]; g=(f-t0-66)/40.-u; q=g%1; on=1. if not HL else 1-ss(f,30,60); g=1 if HL else g; q=((f/40.+u)%1) if HL else q; put(o,(x+s*(.22+.42*q),-1.30,ZC+HW+H*(.60+.16*v[2])),s=.045*min(1,8*q,5*(1-q))*on+1e-4,hide=g<0 or on<.02)
    for o,u,z,y,s in WA: x=((u+f/150.)%1)*11-5.5; put(o,(x,-1.0+.2*y,ZC+z*.95),s=s)
    inv={v:k for k,v in DEAD.items()}
    for o,k,an,rr,v in BB:
        i=inv[k]; x=i*W+.4; t=114+12*k; g=(f-t-10*v)/90.; q=min(max(g,0),1) if not HL else 1.; put(o,(x+.35*math.cos(an)+2.2*q*q,-1.15,ZC+HW*.85+.2*math.sin(an)-1.1*q*v),(an,q*4,0),s=rr*min(1,6*max(q,0))*(1-ss(q,.75,1))+1e-4,hide=q<=0 or q>=1 or HL)
    for o,x,z,u,rt in ST: k=ss(f,4+40*u,44+40*u); e_=1-ss(f,130+40*u,175+40*u); put(o,A_([x-5,-1.0,3.05])*(1-k)+A_([x,-1.05,z])*k,rt+f*.02,s=min(1,8*k)*e_+1e-4,hide=k<=0 or e_<.02)
