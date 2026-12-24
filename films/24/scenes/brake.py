# two cells with the same DNA damage. Above: p53 (gold) stops it, and it dies cleanly. Below: no p53, it divides and divides. 0..240
r=R3(9); collagen(90,(-8,8),(2.2,5),(-6.5,6.5),4); view=std((.5,-13.4,1.1),(0,0,.1)); NM=F_('nu',(.40,.16,.38),bump=.35,nscale=6,mottled=.3)
mk=dict(mem=F_('cm',(.70,.46,.50),bump=.35,nscale=5),cyt=F_('cc',(.86,.66,.68),rough=.55,coat=.1)); bk_=dict(mem=F_('tm',(.46,.28,.50),bump=.45,nscale=5),cyt=F_('tc',(.66,.46,.66),rough=.55,coat=.1))
TOP=Cell(1.55,3,nuc=(),l=5,rough=.04,**mk); ZT,ZB=2.45,-1.95; v,f_=ico(4); 
def nucleus(m,R,seed,irr=.03): return data(v*A_([1,.62,.92])*(1+irr*nz(v,3,seed))[:,None]*R,f_,m)
NT=inst(nucleus(NM,.78,2)); p5=blob(glow('p53',(1.,.72,.18),.8),4,.15,2,l=2); G=[(inst(p5),r.uniform(0,2*np.pi),r.uniform(.2,.95),r.uniform(0,6,3),r.uniform()) for _ in range(34)]
br=beads([[0,0,0],[.10,0,.08],[-.08,0,.10],[.04,0,-.11]],[.07,.05,.05,.05],glow('brk',(1.,.14,.08),1.7),l=2); BK=[(inst(br),r.uniform(-.42,.42),r.uniform(-.38,.38),r.uniform(0,6)) for _ in range(7)]
# parcels
PC=[]; 
for i in range(13): a=i*2.4; q=.35+.85*math.sqrt((i+.5)/13); PC.append((Cell(.44+.10*r.uniform(-1,1),20+i,nuc=((0,0,.42,.38,i),) if i%3 else ((-.2,.1,.26,.24,0),(.25,-.15,.24,.2,1)),l=4,nucm=F_('pyk',(.20,.05,.20),bump=.2),**mk),A_([q*math.cos(a),-.1-.2*r.uniform(),q*math.sin(a)]),r.uniform()))
# lower family: 1 -> 2 -> 4 -> 8
FAM=[]; 
for g in range(8): c=Cell(1.0,40+g,nuc=(),l=4 if g else 5,rough=.05+.012*g,**bk_); n=inst(nucleus(F_('bn%d'%(g%3),((.26,.07,.28),(.22,.06,.30),(.30,.08,.24))[g%3],bump=.4,nscale=5,mottled=.4),1.,50+g,.05+.02*g)); FAM.append((c,n,[(inst(br),r.uniform(-.5,.5),r.uniform(-.45,.45),r.uniform(0,6)) for _ in range(5)]))
SP=[(84,112),(134,162),(186,214)]; AX=[(1,.05),(.12,1),(1,-.25)]; SEP=[(1.02,.62),(.86,.76),(.70,.48)]
def fam(i,f):   # centre, radius, stretch of family member i at frame f
    p=A_([0,0.]); R=1.42; st=0; ax=(1,0); vis=True
    for g,(a,b) in enumerate(SP):
        bit=(i>>g)&1; u=ss(f,a,b); d=A_(AX[g],float); d=d/np.linalg.norm(d); d=np.array([d[0],d[1]*(1 if (i&((1<<g)-1))%2==0 else -1)]); p=p+d*SEP[g][0]*u*(1 if bit else -1); R=R*(1-.215*u); 
        if bit and f<=a: vis=False
        if 0<u<1: st=math.sin(np.pi*u); ax=d
    return p,R,st,ax,vis
def frame(f):
    dm=ss(f,14,26); sh=ss(f,92,140); dead=ss(f,132,162); wob=.02*math.sin(f*.1)
    TOP.at((0,0,ZT),(0,wob,0),sc=max(1e-3,(1-.34*sh)*(1-dead*.55))); hide(TOP.e,dead>=.98); fr=1-.30*sh; nd=1-ss(f,130,146); put(NT,(0,-.50*(1-.25*sh),ZT),(0,wob*2,0),s=max(1e-3,fr*nd),hide=nd<=0)
    for o,x,z,a in BK: k=dm*(1-ss(f,120,138)); put(o,(x*fr,-.50-.50*fr,ZT+z*fr),(0,a+f*.05,0),s=(1+.15*math.sin(f*.4+a))*k+1e-3,hide=k<=0)
    for o,a,q,rt,u in G: k=ss(f,30+34*u,46+34*u)*(1-ss(f,124+10*u,140+10*u)); R_=q*.80*(1-.25*k)*fr; ph=a+f*.012; out=1.2*(1-ss(f,30+34*u,60+34*u)); put(o,((R_+out)*math.cos(ph),-.62-.42*fr*math.sqrt(max(0,1-q*q)),ZT+(R_*.9+out)*math.sin(ph)),rt+f*.02,s=k*1.0+1e-3,hide=k<=0)
    for c,p,u in PC: k=ss(f,128+10*u,154+8*u); dr=ss(f,150,238); c.at((p[0]*(.55+.45*k+.55*dr),p[1],ZT+p[2]*(.55+.45*k+.40*dr)),(0,u*6+f*.006,0),sc=max(1e-3,k*(1-.35*dr*u))); hide(c.e,k<=.02)
    for i,(c,n,bb) in enumerate(FAM):
        p,R,st,ax,vis=fam(i,f); hide(c.e,not vis); n.hide_render=not vis; ang=-math.atan2(ax[1],ax[0]); pos=A_([p[0],.04*(i%3),ZB+p[1]]); c.at(pos+A_([0,0,.02*math.sin(f*.09+i)]),(0,ang if st>0 else 0,0)); q=1+.10*st; c.e.scale=(R*q,R,R/q); put(n,pos+A_([0,-.40*R,0]),(0,i*.8*ss(f,84,110)+wob,0),s=R*(.50+.05*(i%3)+.05*ss(f,150,220)))
        for o,x,z,a in bb: put(o,pos+A_([x*R*.62,-.72*R-.10,z*R*.62]),(0,a+f*.05,0),s=max(1e-3,dm*(1+.15*math.sin(f*.4+a))*min(1,R*.9)),hide=not vis or dm<=0)
