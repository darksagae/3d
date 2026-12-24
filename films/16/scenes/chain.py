# the clotting steps on living surfaces (0-200). left: a tissue cell with tissue factor; right: an awake platelet.
# spark: VIIa sits on tissue factor (8-34), first X becomes active, a little thrombin (50-80). thrombin wakes VIII and V (72-104). burst (112-200)
# MODE=norm; MODE=haemo: VIII is missing, no burst; MODE=emi: an antibody with two hands takes the place of VIII
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','norm'); r=R3(8); ZM=-1.05
MB=Mem(h=.17,r=.088,col=(.86,.60,.72)); 
teal=F_('tc',(.36,.62,.52),rough=.38,bump=.12,nscale=8,mottled=.12,coat=.25)
for o,x,y,z,q in MB.o:
    if x<-1.75 and abs(o.data.vertices[0].co.z)<2 and len(o.data.vertices)>100 and o.scale[0]==o.scale[2] and o.data.materials[0].name.startswith('hd'): pass
hd2=ball(teal,2)
for i,(o,x,y,z,q) in enumerate(MB.o):
    if x<-1.72 and not o.data.materials[0].name.startswith('tl'): o.data=hd2
def prot(col,n,R,sd,sp=.55,name=None): return blob(F_(name or f'p{col}',col,bump=.3,nscale=6,coat=.35),n,R,sd,sp)
TF=beads([[0,0,-.5],[0,0,-.2],[0,0,.12],[.05,0,.42],[.12,0,.74]],[.10,.10,.17,.21,.22],F_('tf',(.80,.34,.24),bump=.3,nscale=7,coat=.35)); C7=prot((.94,.82,.52),9,.30,2); C10=prot((.32,.62,.36),10,.32,3); C10a=C10
C9=prot((.52,.38,.74),11,.36,4); C8=prot((.24,.46,.82),15,.50,5); C5=prot((.20,.64,.66),15,.48,6); C2=prot((.80,.60,.48),9,.27,7); C2a=blob(glow('thr',(1.,.42,.10),.50),9,.27,7,.55); C10g=blob(glow('xa',(.42,.86,.34),.30),10,.32,3,.55)
put_=lambda me,p,s=1.: inst(me,p,s=s)
XT=-2.75; tf=[inst(TF,(XT,-.75,ZM)),inst(TF,(-4.2,.7,ZM)),inst(TF,(-2.9,1.9,ZM))]; c7=inst(C7); 
P9=A_([-.75,-.80,ZM+.34]); P5=A_([1.72,-.80,ZM+.50]); HZ=ZM+.42
c9=inst(C9); c8=inst(C8) if MD=='norm' else None; c5=inst(C5); c10b=inst(C10g)
ab=None
if MD=='emi':   # antibody: stem and two arms of different colour
    ab=empty(); st=F_('as',(.88,.86,.80),bump=.2,coat=.4); inst(tubed([[0,0,1.05],[0,0,.62],[0,0,.20]],.15,st,12),par=ab); inst(beads([[0,.0,.95],[0,0,.62],[0,0,.32]],[.20,.20,.18],st),par=ab)
    ab.scale=(1.35,)*3
    for s_,cc in ((-1,(.98,.70,.22)),(1,(.92,.40,.62))): inst(beads([[s_*.18,0,.14],[s_*.40,0,-.08],[s_*.62,0,-.30]],[.17,.19,.19],F_(f'ar{s_}',cc,bump=.2,coat=.4)),par=ab)
# floating factors that are used: X -> Xa -> partner, prothrombin -> thrombin
NX_=5 if MD=='haemo' else 26; X10=[(inst(C10,s=.62),inst(C10g,s=.62),i,r.uniform(0,6,3),r.normal(0,1,3)) for i in range(NX_)]
NT_=7 if MD=='haemo' else 92; PT=[(inst(C2,s=.62),inst(C2a,s=.62),i,r.uniform(0,6,3),r.normal(0,1,3)) for i in range(NT_)]
FR=[(inst(q,s=.55),r.uniform(-4.2,4.2),r.uniform(1.6,4.),r.uniform(1.2,5.4),r.uniform(0,6,3)) for q in [C2,C10]*9]
view=std((.7,-12.2,1.7),(0,0,.55),fs=1.4); fog(5,.3)
TS=[(46,'t'),(56,'t'),(66,'t'),(150,'t'),(176,'t')]+[(112+3.6*i,'n') for i in range(21)]
TT=[62,70,78,150,164,178,190]+[118+.95*i for i in range(85)]
def fly(o,p,a,b,t,rt,bow=.6): u=ST(np.clip(t,0,1)); q=a*(1-u)+b*u; q=q+A_([0,-.3*math.sin(np.pi*u),bow*math.sin(np.pi*u)]); put(o,q,rt*(1-u),hide=t<0); return q
def frame(f):
    w=lambda x:.05*math.sin(x*.8+f*.035); MB.go(lambda X,Y:ZM+.05*np.sin(X*.8+f*.035)+0*X)
    for o,x in zip(tf,(XT,-4.2,-2.9)): o.location.z=ZM+w(x)
    s7=A_([XT+.42,-.95,ZM+.98+w(XT)]); fly(c7,0,A_([-1.2,-1.3,6.4]),s7,max(0,(f-4)/34.),A_([2,3,1.]))
    p9=P9+A_([0,0,w(P9[0])]); p5=P5+A_([0,0,w(P5[0])]); put(c9,p9+A_([.03*math.sin(f*.09),0,0]),(0,.1*math.sin(f*.07),0))
    w8=A_([-.10,.18,.92]); cof=ss(f,100,112)
    if c8: fly(c8,0,A_([-1.6,-.6,6.2]),p9+A_([.62,.10,.50]),max(0,(f-58)/44.),A_([2,1,3.]))
    if ab: q=fly(ab,0,A_([.2,-1.0,6.4]),p9+A_([.78,-.30,.92]),max(0,(f-58)/44.),A_([.5,1.4,1.]))
    fly(c5,0,A_([3.4,-.6,6.4]),p5+A_([.50,.12,.30]),max(0,(f-64)/40.),A_([1,2,1.]))
    first=ss(f,64,84); put(c10b,(1-first)*(s7+A_([.6,-.1,-.1]))+first*(p5+A_([-.34,-.12,-.10]))+A_([0,0,.5*math.sin(np.pi*first)]),hide=f<58)
    burst=MD!='haemo'
    for a,b,i,rt,v in X10:   # X touches its enzyme, becomes active, goes to factor V
        t0,k=TS[i]
        if k=='n' and not burst: put(a,hide=True); put(b,hide=True); continue
        en=s7+A_([.55,-.12,.0]) if k=='t' else p9+A_([1.28,-.35,.05]); s0=en+A_([(2.6*math.sin(i*2.1) if k=='n' else v[0]*.8),-.2+.5*v[1],3.2+1.3*((i*.618)%1)]); t=(f-t0)/18.
        if t<1: put(b,hide=True); put(a,hide=False); u=ST(max(0,min(1,t))); idle=A_([.12*math.sin(f*.05+rt[0]),0,.12*math.cos(f*.06+rt[1])]); put(a,(s0+idle)*(1-u)+en*u,rt*(1-u),s=.62*(ss(f,t0-38,t0-18) if t0>60 else 1)+1e-3,hide=t0>60 and f<t0-38)
        else: put(a,hide=True); u=ST(min(1,(f-t0-20)/26.)) if f>t0+20 else 0; e2=p5+A_([-.30,-.25,.10]); q=en*(1-u)+e2*u+A_([0,-.2*math.sin(np.pi*u),.35*math.sin(np.pi*u)]); fd_=1-ss(f,t0+44,t0+52); put(b,q,rt*0+u,s=.62*fd_+1e-3,hide=fd_<.02)
    for a,b,i,rt,v in PT:   # prothrombin is cut, thrombin flies off
        t0=TT[i]; early=i<3; en=(p5+A_([.05,-.55,.35])) if t0>74 or not early else s7+A_([1.1,-.2,.1]); s0=en+A_([v[0]*1.1+.8,-.3-.2*abs(v[1]),3.0+abs(v[2])*1.2]); t=(f-t0+18)/18.
        if t<1: put(b,hide=True); u=ST(max(0,t)); gi=ss(f,t0-40,t0-22) if t0>45 else 1; put(a,s0*(1-u)+en*u+A_([.1*math.sin(f*.05+rt[0]),0,0])*(1-u),rt*(1-u),s=.62*gi+1e-3,hide=gi<.02)
        else:
            put(a,hide=True); d=f-t0; 
            if i<3: tg=[p9+A_([.9,-.2,1.2]),p5+A_([.7,-.2,1.0]),p9+A_([1.1,-.4,1.7])][i]
            else: tg=A_([-3.1+6.3*((i*.7549)%1),-.8+.6*v[1]*.6,.35+4.4*((i*.5698)%1)])
            u=1-math.exp(-max(0,d)/16.); put(b,en*(1-u)+tg*u+A_([.10*math.sin(f*.07+rt[0]),0,.10*math.cos(f*.06+rt[1])])*u,rt+f*.02,s=.62,hide=False)
    for o,x,y,z,rt in FR: put(o,(x+.25*math.sin(f*.03+rt[0]),y,z+.2*math.cos(f*.035+rt[1])),rt+f*.012)
