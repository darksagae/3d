# a drop of cerebrospinal fluid under the microscope, loop 0-119. MODE bact: cloudy, neutrophils, germ in pairs, little sugar | viral: clear, lymphocytes, normal sugar
# MODE tb: slightly yellow, lymphocytes, fine web, very few rods | cry: round yeasts in thick clear coats, few cells
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','bact'); q=R3(dict(bact=3,viral=5,tb=7,cry=9)[MD]); R0=2.95
tint=dict(bact=((.80,.76,.52),.30),viral=((.66,.84,.96),.10),tb=((.90,.78,.40),.17),cry=((.60,.72,.80),.12))[MD]; dm=see('drop',tint[0],tint[1],rough=.04,coat=1.); DR=inst(ball(dm,6,(1,.42,1.04),b=.012,fr=2),(0,.35,0),s=R0*1.04)
rim=F_('rim',tuple(.55*c+.35 for c in tint[0]),rough=.12,coat=1.); a_=np.linspace(0,2*np.pi,200); inst(tubed(np.column_stack([np.cos(a_)*R0*1.035,0*a_+.30,np.sin(a_)*R0*1.075]),.030,rim,8))
IT=[]
def fit(n,rad,y=(-.25,.25),tries=6000):
    out=[]
    for _ in range(tries):
        if len(out)>=n: break
        r=q.uniform(rad[0],rad[1]); a=q.uniform(0,6.283); d=(R0-r-.12)*q.uniform()**.5; p=A_([d*math.cos(a),q.uniform(*y),d*math.sin(a)])
        if all(np.hypot(p[0]-P[0],p[2]-P[2])>r+s+.05 for P,s,_ in IT): IT.append((p,r,len(IT))); out.append((p,r))
    return out
OB=[]   # kind, object, position, phases
def add(kind,o,p,am=.10): OB.append((kind,o,A_(p),q.uniform(0,6.28,5),am))
if MD=='bact':
    for i,(p,r) in enumerate(fit(23,(.40,.50))): add('c',neutrophil(r,seed=i%9,l=4),p,.07)
    dp=diplo_me(.085); [add('g',inst(dp,r=q.uniform(0,6,3)),p,.12) for p,r in fit(46,(.13,.14),(-.5,.1))]
if MD in('viral','tb'):
    for i,(p,r) in enumerate(fit(15 if MD=='viral' else 17,(.34,.42))): add('c',lymphocyte(r,seed=i%8+2,l=4),p,.09)
if MD=='tb':
    rd=rodd(.20,.030,F_('afb',(.74,.05,.16),rough=.3,coat=.5),.10); [add('g',inst(rd,r=(0,q.uniform(0,6),0)),p,.08) for p,r in fit(4,(.20,.21),(-.45,-.2))]
    fb=F_('web',(.93,.86,.62),coat=.2)
    for i in range(34): a,b=q.uniform(0,6.28,2); P=A_([[R0*.97*math.cos(a),q.uniform(.1,.6),R0*.97*math.sin(a)],[q.normal(0,.9),q.uniform(.0,.5),q.normal(0,.9)],[R0*.97*math.cos(b),q.uniform(.1,.6),R0*.97*math.sin(b)]]); inst(tubed(_PI([0,.5,1],P)(np.linspace(0,1,40)),.009,fb,5))
if MD=='cry':
    ym=F_('yst',(.80,.70,.44),rough=.35,bump=.15,nscale=6,coat=.5); yb=ball(ym,4,b=.02); wl=F_('ywl',(.95,.90,.72),coat=.6); cp=see('ycp',(.92,.95,1.),.24,rough=.12,coat=.8); cb=ball(cp,4,b=.02,fr=3)
    for i,(p,r) in enumerate(fit(15,(.46,.66))):
        e=empty(); k=r*.48; inst(yb,s=k,par=e); inst(tubed(np.column_stack([np.cos(a_),0*a_,np.sin(a_)]),.07,wl,8),s=k*1.0,par=e,p=(0,-.02,0)); inst(cb,s=r,par=e)
        if i%3==0: inst(yb,(k*1.15,-.05,k*.45),s=k*.52,par=e)
        add('e',e,p,.08)
    for i,(p,r) in enumerate(fit(3,(.32,.36))): add('c',lymphocyte(r,seed=i+2,l=4),p,.08)
    ink=ball(F_('ink',(.030,.030,.040),rough=.6,coat=0),1); 
    for _ in range(900):
        a=q.uniform(0,6.283); d=R0*.98*q.uniform()**.5; p=A_([d*math.cos(a),q.uniform(.3,.8),d*math.sin(a)])
        if all(np.hypot(p[0]-P[0],p[2]-P[2])>s*1.02 for P,s,_ in IT[:15]): add('i',inst(ink,s=q.uniform(.018,.045)),p,.03)
gs=F_('glc',(.98,.96,.90),rough=.3,coat=.6); hx=beads([[.10*math.cos(t),0,.10*math.sin(t)] for t in np.linspace(0,2*np.pi,7)[:-1]]+[[.17*math.cos(1.05),0,.17*math.sin(1.05)]],[.050]*6+[.038],gs,l=2)
for p,r in fit(dict(bact=4,viral=26,tb=3,cry=8)[MD],(.15,.16),(-.55,-.2)): add('g',inst(hx,r=(0,q.uniform(0,6),0)),p,.13)
view=std((0,-12.9,.35),(0,0,-.35),fs=2.6)
def frame(f):
    w=2*np.pi*f/120.
    for k,o,p,h,am in OB:
        P=p+am*A_([math.sin(w+h[0]),.3*math.sin(w+h[2]),math.cos(w*(1 if h[3]<4 else 2)+h[1])*.8])
        if k=='c': o.at(P,(0,.25*math.sin(w+h[4]),0))
        else: o.location=tuple(P)
