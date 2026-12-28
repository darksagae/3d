# in a muscle cell: a ribosome reads the message and joins the links from the beans into a new chain, one after another; muscle fibres behind. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(5); view=std((.4,-13.2,1.0),(0,0,-.45),fs=.55); STEP=20.; SP=.62
# muscle threads behind: bands of thick and thin filaments
thk,thn,zd=F_('myo',(.74,.26,.24),bump=.3,coat=.3),F_('act',(.90,.62,.50),bump=.2,coat=.3),F_('zd',(.52,.20,.30),bump=.4)
for j,z in enumerate(np.arange(-12.15,8,1.55)):
    y=5.2+.5*(j%2); X0=-9+(j%3)*.5
    for k in range(6):
        x=X0+k*3.4
        for q in np.linspace(-.52,.52,5): tube(A_([[x-.95,y,z+q],[x,y,z+q],[x+.95,y,z+q]]),.075,thk,8)
        for q in np.linspace(-.62,.62,7): tube(A_([[x-1.7,y+.12,z+q],[x-.35,y+.12,z+q]]),.032,thn,6); tube(A_([[x+.35,y+.12,z+q],[x+1.7,y+.12,z+q]]),.032,thn,6)
        inst(ball(zd,2,(.09,.12,.72)),(x-1.7,y,z))
# ribosome: small part below, large part above, open towards us
sb,lb=F_('rs',(.56,.62,.78),bump=.35,nscale=4,coat=.3,mottled=.15),F_('rl',(.44,.50,.70),bump=.35,nscale=4,coat=.3,mottled=.15); q=R3(8); P=[];R_=[]
for d in fib(90):
    p=d*A_([1.55,.75,1.0])
    if p[1]>-.25: P.append(p+A_([0,.75,1.45])); R_.append(q.uniform(.36,.50))
for a in np.linspace(.15,np.pi-.15,11): P.append(A_([1.62*math.cos(a),.25,1.25+1.10*math.sin(a)])); R_.append(.42)
inst(beads(A_(P),A_(R_),lb,l=3)); P=[];R_=[]
for d in fib(60):
    p=d*A_([1.65,.7,.50])
    if p[1]>-.35: P.append(p+A_([0,.62,-1.45])); R_.append(q.uniform(.32,.42))
inst(beads(A_(P),A_(R_),sb,l=3))
# message: a strand with bases, three by three
ms=F_('mr',(.86,.50,.30),coat=.4); bc=[F_('b%d'%i,c,coat=.4) for i,c in enumerate(((.90,.76,.34),(.46,.66,.80),(.56,.74,.46),(.80,.44,.50)))]; msg=empty(); X=np.linspace(-9,18,700); tube(np.column_stack([X,0*X-.22,-.93+.04*np.sin(X*6)]),.075,ms,9,msg); bs=[ball(m,2,(.62,.7,1.5)) for m in bc]
for i in range(-42,86): inst(bs[int(r.integers(4))],(i*SP/3+.0,-.22,-.76+.04*math.sin(i*SP*2)),s=.085,par=msg)
# carriers (tRNA)
tr=F_('trna',(.42,.70,.58),bump=.25,coat=.4); t=np.linspace(0,1,40); TP=np.column_stack([.16*np.sin(t*np.pi)*(t>.0),.05*np.sin(t*9),-.60+1.25*t]); TM=[tubedr(TP,.115+.05*np.sin(t*np.pi)+.035*np.sin(t*22),tr,12),tubedr(np.column_stack([-.02-.38*t,0*t,.05+.12*np.sin(t*3)]),.12*(1-.4*t),tr,10)]; pr=ball(tr,2)
N=26; TR=[]; AA=[]; SQ=[int(q) for q in r.integers(0,7,N+20)]
for i in range(N):
    e=empty(); [inst(m,par=e) for m in TM]; [inst(pr,(x,-.02,-.66),par=e,s=.075) for x in (-.16,0,.16)]; TR.append(e); AA.append(inst(ball(AAm(SQ[i]),3,b=.05,seed=i),s=.185))
FL=[(inst(ball(AAm(i),3,b=.05,seed=i)),A_([r.uniform(-3.4,3.4),r.uniform(-.8,2.8),r.uniform(-5.2,5.2)]),r.uniform(0,6)) for i in range(26)]
C0=A_([-SP/2,-.40,.78])
def folded(n):  # place of the link that is n steps old: rises through the tunnel, then folds
    if n<=0: return C0
    path=[C0,C0+A_([-.04,-.10,.36]),C0+A_([-.02,-.18,.72]),C0+A_([.02,-.26,1.08]),C0+A_([.05,-.30,1.44]),C0+A_([.10,-.32,1.80])]
    if n<5: i=int(n); return path[i]*(1-(n-i))+path[i+1]*(n-i)
    s=(n-5); a=s*.62; w=min(1,s/3); return path[5]+A_([-.10*s*0+.52*math.sin(a)*w,.35*(1-math.cos(a))*w,.125*s+.12*w*math.sin(a*1.7)])
SH=7   # links already joined at the start
def frame(f):
    s=f/STEP; n0=math.floor(s); u=s-n0; mv=n0+float(ss(u,.62,.96)); msg.location=(-mv*SP,0,0)
    for i in range(N):
        a=i-SH; pl=(a-mv)*SP+SP/2      # position over the message
        arr=a-1; t=s-arr                  # this carrier comes during step a-1
        k=float(ss(t,.05,.42)); out=float(ss(t,2.0,2.7)); st=A_([2.9+.5*math.sin(i*2.),-1.0,2.6-1.8*(i%3)]); base=A_([pl,-.30,-.02]); p=st*(1-k)+base*k+A_([-2.4,-.7,-1.1+1.6*(i%2)])*out; e=TR[i]; put(e,p,(0,(1-k)*1.3-1.2*out,0),s=1-.0*out); hide(e,t<-1.0 or t>2.85 or a>N)
        if t<-1.0 or (t>2.85): pass
        sc=float(ss(t,-1.0,-.6))*(1-float(ss(t,2.4,2.85))); e.scale=(max(sc,1e-3),)*3
        jn=s-a-.0; own=p+rot(Euler((0,(1-k)*1.3,0)))@A_([-.40,-.06,.22+.0])+A_([.36,0,.52])*k*1.; joined=(s-arr)-.50   # joined after half a step
        age=mv-(a)+1; tgt=folded(max(0,age-0.0)); h=float(ss(joined,0,.12)); hold=A_([base[0]+0.0,-.40,.78]); pos=own*(1-k)+hold*k; pos=pos*(1-h)+(tgt if age>=1 else hold)*h if age>=1 else pos
        put(AA[i],pos,s=.185*float(ss(t,-1.0,-.6))+1e-3,hide=t<-1.0)
    for o,p,ph in FL: put(o,p+.2*A_([math.sin(f*.04+ph),0,math.cos(f*.035+ph)]),s=.15)
