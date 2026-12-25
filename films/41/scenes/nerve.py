# two nerve cells above the muscle. 0-45 the orange one sends acetylcholine: the muscle squeezes. 45-90 the blue one sends nitric oxide: it lets go. 95-150 the blue cell withers. 150-200 only the squeeze is left
exec(open(HERE+'/lib.py').read()); r=R3(5); view=std((.3,-13.8,1.2),(0,0,-.45),fs=2.8); backwall((.30,.11,.11),4.2)
MC=[]; mm=[F_('smc%d'%k,mixc((.86,.44,.38),(.58,.12,.11),k/9.),bump=.45,nscale=5,coat=.3) for k in range(10)]; nm=F_('smn',(.36,.14,.24),bump=.3)
def spin(L=1.75,R=.36): t=np.linspace(-1,1,60); return tubedr(np.c_[t*L,.04*np.sin(t*4),.05*np.sin(t*3)],R*np.clip(1-np.abs(t)**1.9,0,1)**.8+.012,mm[0],16)
sp=spin(); nu=ball(nm,3,(.34,.10,.12))
for j in range(6):
    for i in range(5):
        for y in (0,.9): e=empty(); o=inst(sp,par=e); o.material_slots[0].link='OBJECT'; inst(nu,(0,-.30,.02),par=e); MC.append((e,o,(i-2)*2.55+(j%2)*1.27+y*.6,y,-1.95-.60*j+.2*y,r.uniform(-.06,.06)))
for i in range(30): t=np.linspace(-7,7,60); tube(np.c_[t,0*t+r.uniform(.5,2.6),r.uniform(-5.6,4.6)+.15*np.sin(t*r.uniform(.5,1.2)+i)],r.uniform(.02,.05),F_('co',(.80,.56,.48),rough=.5),6)
class Nerve:
    def __init__(s,x,z,col,sd):
        q=R3(sd); s.m=F_('nm%d'%sd,col,bump=.3); s.c=F_('nc%d'%sd,mixc(col,(1,1,1),.45),rough=.55,bump=.3,mottled=.15); s.col=col; s.x=x; s.z=z; an=[.5,1.25,2.0,2.75,-.2,3.35]
        s.ce=Cell(.92,sd,mem=s.m,cyt=s.c,nuc=((0,0,.34,.34,0),),gran=((F_('nis',(.56,.40,.60)),16,.04,.08),),feet=[((math.cos(b),0,math.sin(b)),.40,.05) for b in an]+[((0,0,-1),.55,.06)],l=5); s.ce.at((x,-.1,z)); s.B=[]
        t=np.linspace(0,1,40)
        for b in an: L=q.uniform(1.1,2.0); s.B.append((inst(tubedr(np.c_[math.cos(b)*(1.0+L*t)+.12*np.sin(t*7+b),.15+.5*t,math.sin(b)*(1.0+L*t)+.12*np.cos(t*6+b)-.12],.13*(1-t)**.8+.022,s.m,9),(x,-.1,z)),A_([x,-.1,z])))
        s.T=[]
        for tx in (-1.35,-.45,.5,1.35): e=A_([x+tx,-.55,-1.50]); P=(1-t[:,None])**3*A_([x,-.1,z-.9])+3*(1-t[:,None])**2*t[:,None]*A_([x+.05,-.3,z-1.9])+3*(1-t[:,None])*t[:,None]**2*A_([x+tx,-.5,-.2])+t[:,None]**3*e; o=A_([x,-.1,z]); s.B.append((inst(tubedr(P-o,.075-.02*t,s.m,9),o),o)); b_=inst(ball(s.m,3,(1,1,.8)),e,s=.20); s.T.append((b_,e))
N1=Nerve(-1.55,1.75,(.90,.52,.22),1); N2=Nerve(1.60,1.55,(.30,.48,.78),2)
ach=beads(A_([[-.09,0,0],[0,0,.03],[.09,0,0]]),A_([.06,.055,.07]),F_('ach',(1.,.74,.26),coat=.6),l=2); no=beads(A_([[-.055,0,0],[.055,0,0]]),A_([.065,.075]),F_('nog',(.42,.70,1.),coat=.6),l=2)
D1=[(inst(ach),int(r.integers(4)),r.uniform(),r.uniform(-1,1),r.uniform(0,6,3),r.uniform(.4,1.)) for _ in range(110)]; D2=[(inst(no),int(r.integers(4)),r.uniform(),r.uniform(-1,1),r.uniform(0,6,3),r.uniform(.6,1.5)) for _ in range(110)]
LY=[(lymphocyte(.40,50+i),A_(p),t0) for i,(p,t0) in enumerate((((2.75,-1.05,2.35),84),((.75,-1.1,2.35),94),((2.55,-1.05,.75),104)))]
def frame(f):
    k=ss(f,10,40)*(1-ss(f,58,84))+ss(f,122,186); fire1=ss(f,4,12)*(1-ss(f,44,54))+ss(f,112,126); fire2=ss(f,48,56)*(1-ss(f,90,104)); d=ss(f,94,152)
    for e,o,x,y,z,t in MC: w=k*(1+.0*x); put(e,(x*(1-.16*w),y,z),(0,t,0)); e.scale=(1-.24*w,1+.18*w,1+.30*w); o.material_slots[0].material=mm[int(min(9,max(0,k*9.3)))]
    for N in (N1,N2): 
        fr=fire1 if N is N1 else fire2; g=1+.04*fr*math.sin(f*.8); dd=d if N is N2 else 0; N.ce.deform(lambda V:V*g*(1-.42*dd)*(1+.10*dd*np.sin(V[:,[0]]*9)*np.cos(V[:,[2]]*8)))
        for o,p in N.B: o.scale=((1-.42*dd),)*3
        for o,p in N.T: put(o,p,s=.20*(1+.25*fr*max(0,math.sin(f*.8)))*(1-dd)+1e-3,hide=dd>.9)
    ramp(N2.m,mixc(N2.col,(.42,.36,.34),d)); ramp(N2.c,mixc(mixc(N2.col,(1,1,1),.45),(.55,.48,.45),d))
    for D,N,wins in ((D1,N1,((6,48),(116,196))),(D2,N2,((50,94),))):
        for o,i,u,jx,rt,dp in D:
            on=False
            for a,b in wins:
                q=(f-a-16*u)/18.; n=math.floor(q); kk=q-n; st=a+16*u+18*n
                if q>=0 and st<b-6: on=True; break
            if on: p=N.T[i][1]+A_([.75*jx*kk,-.10-.25*kk,-.16-dp*kk]); put(o,p,rt+A_([0,f*.1,0]),s=min(1,6*kk,4*(1-kk))+1e-3,hide=False)
            else: hide(o,True)
    for c,p,t0 in LY: a=ss(f,t0,t0+34); b=ss(f,152,186); c.at(p+A_([(3.4 if p[0]>1.6 else -.6)*(1-a),0,3.6*(1-a) if p[0]<1.6 else 0])+A_([4.2*b,0,0])+.04*A_([math.sin(f*.1+t0),0,math.cos(f*.1)]),(0,.1*math.sin(f*.08+t0),0),sc=1.); hide(c.e,f<t0 or b>.98)
