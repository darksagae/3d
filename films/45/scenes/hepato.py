# two liver cells with a tiny bile canal between them, blood above. Yellow bilirubin leaves albumin, gets two sugar acids from an enzyme, turns green and is pumped into the canal. loop 0..119
exec(open(HERE+'/lib.py').read()); r=R3(5); view=std((.3,-13.6,1.0),(0,0,-.40),fs=2.8); w0=2*np.pi/120; T=120.
RH=2.55; C=[]; CX=(-2.62,2.62); CZ=-1.15
for i,x in enumerate(CX): c=Cell(RH,30+i,mem=HM(),cyt=HC(),nuc=((-.42 if i==0 else .42,-.10,.25,.25,0),),gran=((MI(),30,.022,.042),(GL(),18,.02,.036)),rough=.03,squash=(1,.8,1),l=5); c.at((x,0,CZ)); C.append(c)
# canal between them
CAN=A_([0,-.85,CZ+.05]); cm=F_('can',(.86,.60,.44),bump=.35,coat=.3); a=np.linspace(0,2*np.pi,90); inst(tubed(np.column_stack([np.cos(a)*.50*(1+.05*np.sin(a*5)),0*a-.86,np.sin(a)*.62]),.075,cm,10),(0,0,CZ+.05)); inst(ball(F_('cani',(.20,.26,.05),rough=.3,coat=.6,bump=.2),4,(.50,.10,.62)),(0,-.80,CZ+.05))
mv=tubedr([[0,0,0],[0,0,.10],[0,0,.17]],[.034,.032,.014],cm,7); [inst(mv,(.47*math.cos(b),-.92,CZ+.05+.59*math.sin(b)),(0,-b-np.pi/2,0)) for b in np.linspace(0,2*np.pi,27)[:-1] if abs(math.sin(b*1.5+.8))>.25]
jn=F_('jun',(.44,.16,.14),bump=.3); [inst(blob(jn,5,.12,k),(0,-.92,CZ+.05+s*.74)) for k,s in enumerate((-1,1))]; [tube(A_([[0,-.80,CZ+s*.80],[.02,-.80,CZ+s*1.6],[0,-.7,CZ+s*2.3]]),.05,HM(),8) for s in (-1,1)]
pump=F_('mrp',(.30,.56,.62),bump=.3,coat=.4); PU=[(inst(beads(A_([[-.10,0,-.12],[.10,0,-.12],[-.12,0,.10],[.12,0,.10]]),.095,pump,l=2),(sx*.56,-.98,CZ+dz),(0,sx*1.45,0)),sx,dz) for sx in (-1,1) for dz in (-.22,.32)]
alp=ball(F_('alp',(.36,.50,.86),coat=.4),2); [inst(alp,(.60*math.cos(b),-.96,CZ+.05+.72*math.sin(b)),s=.055) for b in np.linspace(.2,6.4,15)]
# lining and blood
X=np.linspace(-7,7,160); ln=F_('env',(.86,.42,.34),bump=.3,nscale=4,coat=.25); ZL=1.95
for a_,b_ in zip(np.arange(-6.5,6.6,1.1),np.arange(-5.62,7.5,1.1)): u=np.linspace(0,1,30); inst(tubedr(np.column_stack([a_+(b_-a_)*u,0*u-.75,ZL+.05*np.sin((a_+(b_-a_)*u)*1.1)]),.075*np.sqrt(np.clip(1-np.abs(2*u-1)**8,0,1))+.01,ln,10))
rb=LoopRed(7,(-7,7),(.2,2.2),(3.2,4.5),.62,120,4)
alm=albumin(.40); by,bg=bilir(.42),bilir(.42,GRm()); su=beads(A_([[math.cos(q),0,math.sin(q)] for q in np.arange(6)*np.pi/3])*.075,.055,F_('gluc',(.95,.93,.86),coat=.4),j=.03,l=2)
PA=spread(14,((-3.6,3.6),(-1.3,-.3),(2.45,4.3)),.85,9); AF=[(inst(alm),p,r.uniform(0,6,3),inst(by) if i%3==0 else None) for i,p in enumerate(PA)]
EZ=[Jaw(F_('ugt',(.58,.34,.66),bump=.3,nscale=6,coat=.35),.62,3+i) for i in range(2)]; EP=[A_([-1.75,-1.12,CZ+1.05]),A_([1.75,-1.12,CZ+1.05])]
MO=[]
for i in range(6): e=empty(); y=inst(by,par=e); g=inst(bg,par=e); s=[inst(su,(sx*.13,-.03,-.12),par=e) for sx in (-1,1)]; MO.append((e,y,g,s,(i%2),(i//2)/3.+(i%2)/6.,inst(alm)))
altm=ball(F_('alt',(.94,.66,.70),coat=.4),2); ALT=[(inst(altm),A_([CX[i%2]+q[0],-1.0,CZ+q[1]]),r.uniform(0,6)) for i,q in enumerate(spread(26,((-1.5,1.5),(-1.6,1.4)),.42,4))]
gd=ball(BILEm(),2); GD=[(inst(gd),r.uniform(),r.uniform(-.28,.28),r.uniform(0,6)) for _ in range(14)]
lerp=lambda a,b,u:A_(a)*(1-u)+A_(b)*u
def frame(f):
    w=w0*f; rb.go(f)
    for o,p,rt,b in AF:
        x=(p[0]+3.8+7.6*f/T)%7.6-3.8; s=min(1,5*(3.8-abs(x))+.01); q=A_([x,p[1],p[2]+.08*math.sin(w+rt[0])]); put(o,q,rt+A_([0,w,0]),s=s); (put(b,q+A_([0,-.17,0]),(0,.5*math.sin(w+rt[1]),0),s=s) if b else 0)
    for o,p,ph in ALT: put(o,p+.07*A_([math.sin(w+ph),0,math.cos(w+2*ph)]),s=.062)
    for o,sx,dz in PU: o.scale=(1+.10*math.sin(3*w+dz*9),1,1)
    kk=[0,0]
    for e,y,g,s,sd,u,al in MO:
        k=(f/T+u)%1; sx=-1 if sd==0 else 1; E_=EP[sd]; st=A_([sx*4.2,-1.0,2.95]); en=A_([sx*1.95,-1.0,2.42]); inn=A_([sx*1.95,-1.05,1.05]); a=ss(k,0,.20); b=ss(k,.20,.34); c=ss(k,.34,.44); d=ss(k,.60,.76); h=ss(k,.76,.86)
        p=lerp(st,en,a); p=lerp(p,inn,b); p=lerp(p,E_+A_([0,-.10,.02]),c); pp=A_([sx*.80,-1.10,CZ+.06]); p=lerp(p,pp,d); p=lerp(p,CAN+A_([sx*.12,-.22,.05]),h); fall=ss(k,.88,1.); p=p+A_([0,.10*fall,-.25*fall])
        put(e,p,(0,.6*math.sin(6*k)+(1-c)*.5,0),s=min(1,16*k)*(1-fall)+1e-3); ch=ss(k,.47,.57); hide(y,ch>.5); hide(g,ch<=.5); kk[sd]=max(kk[sd],ss(k,.44,.48)*(1-ss(k,.57,.62)))
        for j,o in enumerate(s): q=ss(k,.45+.05*j,.51+.05*j); fr=E_-p+A_([(-1)**j*.8,-.2,.75]); o.location=tuple(lerp(fr,[(-1)**(j+1)*.13,-.03,-.12],q)); o.scale=(max(ss(k,.42+.05*j,.46+.05*j),1e-3),)*3
        ao=p+A_([0,.17,.0]) if k<.20 else en+A_([0,.17,0])+A_([-sx*(k-.20)*9,0,.9*ss(k,.2,.34)]); put(al,ao,(0,3*k,0),s=min(1,16*k)*(1-ss(k,.40,.50))+1e-3,hide=k>.5)
    for i,j in enumerate(EZ): j.at(EP[i]+A_([.02,.05,0]),(0,np.pi/2+.08*math.sin(w+i),0),kk[i])
    for o,u,x,ph in GD: k=(f/T+u)%1; put(o,(x*(1-.4*k)+.03*math.sin(w+ph),-.93,CZ+.42-.80*k),s=.075*min(1,8*k,8*(1-k))+1e-3)
