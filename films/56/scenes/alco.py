# one patch of nerve membrane: brakes (real GABA-A) and accelerators (NMDA). from film 53. MODE status 0-219: a long seizure pulls the brakes inside (30-100), then a benzodiazepine reaches those that are left (112-160). Also MODE alco 0-220: ethanol comes, then months of drinking change the receptors
# MODE storm 0-240: ethanol leaves, calcium floods in (50-130), diazepam sits on the brakes (130-165), calm, receptors recover
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','alco'); AL=MD=='alco'; SE=MD=='status'; ZT=.35; q=R3(7)
Bil(x=(-4.6,4.7),y=(-.75,5.2),top=ZT,th=.80,h=.22,r=.11)
X_,Z_=np.meshgrid(np.linspace(-6,6,90),np.linspace(-.35,-13,60),indexing='ij'); W0=np.column_stack([X_.ravel(),3.6-.02*X_.ravel()**2+.5*np.sin(Z_.ravel()*.9),Z_.ravel()]); wc=np.tile(A_([.34,.36,.56]),(len(W0),1))*(1+.10*nz(W0,.8,3))[:,None]; wall=cmesh('bk',W0,grid(90,60),wc,vmat('bkm',rough=.6,bump=.25,ns=2,coat=.1,mott=.2))
KS=.0225
class GA:
    def __init__(s,x,y,sink=None): s.e=empty(); s.g=GabaA('D',par=s.e,k=KS,zt=0,lod=2.0); s.x,s.y,s.sink=x,y,sink; s.v,s.f=None,None
class NM:
    def __init__(s,x,y,rise=None):
        m1,m2=F_('nm1',(.72,.24,.44),coat=.35),F_('nm2',(.86,.40,.52),coat=.35); s.x,s.y,s.rise=x,y,rise; s.e=empty(); s.h=[]
        for sg,m in ((-1,m1),(1,m2)): s.h.append((inst(beads([[.02*sg,.12,-.95],[0,-.05,-.62],[.03*sg,.05,-.28],[0,0,.05],[.10*sg,-.06,.38],[.20*sg,.08,.72],[.12*sg,-.05,1.05],[.26*sg,.05,1.32],[.14*sg,.0,1.60]],[.17,.19,.18,.19,.22,.27,.25,.25,.20],m),par=s.e),sg))
    def open(s,k): [put(o,(sg*(.17+.13*k),0,0),(0,-sg*.10*k,0)) for o,sg in s.h]
G=[GA(-2.35,-.55),GA(.75,-.55,1),GA(-.75,2.3),GA(2.5,2.3,1)]; N=[NM(-.80,-.55),NM(2.35,-.55),NM(-2.6,2.3),NM(.76,-.55,0),NM(1.0,2.4,1),NM(2.7,2.4,2)]
def gz(i,f):   # height of brake i (0 in place, down = taken inside)
    if G[i].sink is None: return 0.
    if SE: return -12.*(ss(f,34,84) if i==1 else ss(f,62,112))
    u=ss(f,112+22*(i==3),146+22*(i==3)) if AL else 1-ss(f,196+14*(i==3),228+14*(i==3)); return -12.*u
def nzz(i,f):
    r=N[i].rise
    if r is None: return 0.
    if SE: return -12.
    u=(1-ss(f,(150,128,166)[r],(186,164,202)[r])) if AL else ss(f,(168,182,190)[r],(196,214,226)[r]); return -12.*u
def eth(f):
    if SE: return 0.
    return ss(f,26,66) if AL else 1-ss(f,6,46)
def puls(f,per,on,ph): u=(f+ph)%per; return ss(u,0,4)*(1-ss(u,on,on+4))
def go_(i,f):
    if gz(i,f)<-.05: return 0.
    if SE: return max(.7*puls(f,44,7,i*13),puls(f,18,11,i*7)*ss(f,142,160))
    b=puls(f,40,8,i*13); e=eth(f); d=0 if AL else ss(f,140,160); hi=puls(f,18,10,i*7); wk=(1 if f<112 else 1-.75*ss(f,112,180)) if AL else .25+.75*ss(f,196,236); return max(b*wk*(1 if e<.5 or AL else .6),hi*(e*wk if AL else max(d,e*.25)))
def no_(i,f):
    if nzz(i,f)<-.05: return 0.
    if SE: d=ss(f,150,184); return max(puls(f,22,16,i*5)*ss(f,0,14)*(1-d),.6*d*puls(f,44,8,i*17))
    b=puls(f,40,9,i*17+20); e=eth(f); d=0 if AL else ss(f,146,172); st=puls(f,22,15,i*5)
    if AL: return b*(1-e)+(b*.8*ss(f,180,205) if f>180 else 0)
    return max(b*.7*(1-ss(f,30,50)),st*ss(f,34,54)*(1-d),b*.6*d)
EV=[]
for f0 in range(0,250,3):
    for i in range(4):
        if go_(i,f0)>.55 and len([1 for e in EV if e[0]=='c'])<46: EV.append(('c',i,f0+q.uniform(0,2)))
    for i in range(6):
        if no_(i,f0)>.5 and len([1 for e in EV if e[0]=='n'])<120: EV.append(('n',i,f0+q.uniform(0,2)))
cl=ball(glow('clm',(.22,.70,.16),.35),2,(.085,)*3); ca=ball(glow('cai',(.30,.80,1.),1.0),2,(.080,)*3); I=[]
for k,i,t in EV:
    s=(G if k=='c' else N)[i]; I.append((inst(cl if k=='c' else ca),s.x,s.y,t,A_([np.clip(s.x+q.normal(0,.9),-3.3,3.3),s.y-.5+q.uniform(-.4,.8),q.uniform(2.3,5.2)]),A_([np.clip(s.x+q.normal(0,.7),-3.2,3.2),s.y-.35+q.uniform(-.2,.5),q.uniform(-4.6,-1.7)]),q.uniform(0,6,3),-.02 if k=='c' else 0))
em=molecule('ethanol',(.96,.94,.88),.10,r=.72,b=.28); ET=Bg(em,64,((-3.4,3.4),(-1.6,2.8),(.75,5.2)),3,amp=.35); EB=Bg(em,16,((-3.2,3.2),(-1.2,1.5),(-4.5,-1.2)),13,amp=.35)
dz=molecule('diazepam',(.95,.82,.36),.066,r=.7,b=.28); DZ=[inst(dz) for _ in range(9)]; view=std((.2,-13.4,4.6),(0,.4,.05),fs=2.6); lp=cyc.area('sp',(0,.5,-4.2),(0,1.5,0),3.,0,(1,.45,.12))
def frame(f):
    x_=np.mean([no_(i,f+d) for i in range(6) for d in (-6,-3,0,3,6)])*3.0; st=ss(f,4,24)*(1-ss(f,152,188)) if SE else 0 if AL else ss(f,40,62)*(1-ss(f,146,176)); hot=np.clip(.25*x_+.75*st*(.8+.2*math.sin(f*.35)),0,1); cool=max(eth(f)*(1-ss(f,130,190)) if AL else 0, 0 if AL else ss(f,160,186)*.6)
    setc(wall,np.clip(paint(paint(wc,.65*cool,(.14,.20,.42)),hot*.92,(1.,.46,.12)),0,1)); wall.data.update(); lp.data.energy=420*hot
    for i,g in enumerate(G): z=gz(i,f); put(g.e,(g.x,g.y,ZT+.10+z),(.0,.25*abs(z)/12.,0)); g.g.set(1.0*go_(i,f)); hide(g.e,z<-11.9)
    for i,n in enumerate(N): z=nzz(i,f); put(n.e,(n.x,n.y,ZT-.02+z),(0,.25*abs(z)/12.,0)); n.open(no_(i,f)); hide(n.e,z<-11.9)
    for o,x,y,t,p0,p1,h,_ in I:
        w=.10*A_([math.sin(f*.05+h[0]),0,math.cos(f*.043+h[1])]); a=ss(f,t-22,t-4); m_=np.clip((f-t+4)/12.,0,1); e=ss(f,t+5,t+34); p=(p0+w)*(1-a)+A_([x,y-.05,2.15])*a; p=p*(1-m_)+A_([x,y-.05,-1.05])*m_; put(o,p*(1-e)+(p1+w)*e)
    e=eth(f)
    for B_,up in ((ET,1),(EB,-1)):
        B_.go(f)
        for i,(o,p,h) in enumerate(B_.o): sg=1 if p[0]>0 else -1; d=1-np.clip(e*1.5-.5*(h[0]/6.28),0,1); put(o,B_.pos(i,f)+A_([sg*5.5*d*d,0,1.0*d*up]),hide=d>.995)
    for j,o in enumerate(DZ):
        if AL: put(o,hide=True); continue
        a=ss(f,118+3*j,150+3*j); tg=[(0,.24),(2,.24)]; sg=-1 if j%2 else 1; h=A_([sg*(4.6-1.7*a-.32*(j%4)),-1.3+.2*(j%3),2.2+.42*j]); p=h+.12*A_([math.sin(f*.05+j),0,math.cos(f*.044+j)])
        if j<2: g=G[(0,2)[j]]; b=ss(f,130+4*j,158+4*j); s_=g.g.site['dzp']; p=p*(1-b)+A_([g.x+s_[0]-.05,g.y+s_[1]-.30,ZT+.10+s_[2]])*b; put(o,p,A_([.2,.5,0])*b+A_([f*.02+j,.3,f*.015])*(1-b),hide=False)
        else: put(o,p,(f*.02+j,.3,f*.015),hide=False)
