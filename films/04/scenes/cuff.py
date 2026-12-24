# measuring the pressure: arm on a table, cuff, dial. 0-14 still, 14-60 the cuff fills and the needle climbs, 70-170 it falls slowly and trembles between the two pressures, 170-199 empty
exec(open(HERE+'/leglib.py').read()); m=vmat('skin',rough=.46,bump=.16,ns=7,coat=.16,mott=.10); SH,EL_,WR=A_([5.3,2.2,8.45]),A_([1.75,.1,.86]),A_([-2.5,-.75,.52])
ARM=[(SH,EL_*.64+SH*.36,1.15,.98,1),(EL_*.64+SH*.36,EL_,.98,.66,1),(EL_+[.0,0,.0],EL_*.62+WR*.38,.70,.74,1),(EL_*.62+WR*.38,WR,.74,.40,1.1),(EL_+[.15,.2,-.15],EL_+[.05,.2,-.2],.50,.48,1),(WR,WR+[-.65,-.10,.0],.38,.36,1.5),(WR+[-.55,-.1,.0],WR+[-1.25,-.18,-.02],.36,.34,2.0)]
FG=[((-1.45,.42,.02),(-2.55,.62,.12),.20,.15),((-1.55,.08,.02),(-2.85,.12,.18),.21,.155),((-1.52,-.28,.02),(-2.70,-.40,.16),.20,.15),((-1.40,-.62,.0),(-2.30,-.86,.10),.17,.13),((-.50,.62,.02),(-1.30,1.18,.14),.22,.165)]
def fsub(P,d):
    for a,b,p,q in FG: a=WR+A_(a); b=WR+A_(b); mid=(a+b)/2+[0,0,.09]; d2=caps_sdf(P,[(a+[.25,0,-.02],mid,p,p*.9,1),(mid,b,p*.92,q,1)],.06); h=np.clip(.5+.5*(d-d2)/.12,0,1); d=d*(1-h)+d2*h-.12*h*(1-h)
    return d
V,F,N=solid(ARM,(-6.2,-2.6,-.4),(6.6,3.9,8.4),.075,.20,fsub); n=nz(V,1.1,3); c=np.tile(A_([.150,.070,.042]),(len(V),1))*(1+.10*n+.05*nz(V,5,4))[:,None]; pal=sm((-V[:,0]-2.4)/.5)*sm((N[:,2]+.1)/.5); c=paint(c,pal*.62,(.52,.29,.20)); c=paint(c,.30*sm((N[:,2]-.2)/.6)*(V[:,0]>-2.6)*(V[:,0]<1.6),(.26,.13,.08)); cmesh('arm',V,F,c,m)
clo=F_('cloth',(.055,.10,.22),rough=.75,bump=.45,nscale=16,mottled=.12,coat=0); hem=F_('hem_',(.03,.055,.13),rough=.7,bump=.3,nscale=16,coat=0); ax=(SH-EL_)/np.linalg.norm(SH-EL_); e1=np.cross(ax,[0,1,0]); e1/=np.linalg.norm(e1); e2=np.cross(ax,e1); CC0=EL_+ax*2.55; NA,NL=90,40; Lg,Tg=np.meshgrid(np.linspace(-1,1,NL),np.linspace(0,2*np.pi,NA),indexing='ij'); CU=obj(np.zeros((NL*NA,3)),grid(NL,NA),clo); HE=[obj(np.zeros((8*NA,3)),grid(8,NA),hem) for _ in (0,1)]
tab=F_('table',(.26,.13,.07),rough=.5,bump=.22,nscale=1.6,mottled=.35,coat=.2); g=np.linspace(-14,14,30); X,Y=np.meshgrid(g,np.linspace(-14,7,30),indexing='ij'); obj(np.stack([X,Y,0*X+.02],-1).reshape(-1,3),grid(30,30),tab)
DC=empty((-.55,-3.05,1.22)); DC.rotation_euler=(-.42,0,0); face=F_('dface',(.88,.86,.80),rough=.4,bump=0,mottled=.02,coat=.3); rimm=F_('drim',(.10,.11,.12),rough=.3,bump=0,mottled=.02,coat=.6); tick=F_('tick',(.04,.04,.05),bump=0); ned=F_('ned',(.72,.04,.03),bump=0,coat=.4); a=np.linspace(0,2*np.pi,80); R=1.12
def dsk(rad,y,m): rr=np.linspace(0,1,5); return inst(data(np.stack([np.outer(rr,np.cos(a))*rad,np.full((5,80),y),np.outer(rr,np.sin(a))*rad],-1).reshape(-1,3),grid(5,80),m),par=DC)
dsk(R,0,face); tube(np.column_stack([R*np.cos(a),0*a-.02,R*np.sin(a)]),.10,rimm,12,par=DC); y=np.linspace(0,.42,8); inst(data(np.stack([np.outer(np.ones(8),np.cos(a))*R*1.04,np.outer(y,np.ones(80)),np.outer(np.ones(8),np.sin(a))*R*1.04],-1).reshape(-1,3),grid(8,80),rimm),par=DC)
AN=lambda p:np.radians(225-270*p/300.)      # pressure to angle
for i in range(31): q=AN(i*10); b=i%2==0; d=A_([math.cos(q),0,math.sin(q)]); tube(np.vstack([d*R*k+[0,-.02,0] for k in (.90,.84,.70 if b else .78)]),.022 if b else .013,tick,6,par=DC)
NE=inst(tubed(np.array([[-.20,0,0],[.3,0,0],[.80,0,0]]),.030,ned,8),(0,-.06,0),par=DC); inst(ball(rimm,3,(.09,.05,.09)),(0,-.07,0),par=DC)
rub=F_('rub',(.03,.03,.035),rough=.5,bump=.1,coat=.2); from scipy.interpolate import splprep,splev
def spl(P,n): t,_=splprep(A_(P,float).T,s=0,k=3); return A_(splev(np.linspace(0,1,n),t)).T
P0=CC0-ax*1.0-e2*0-e1*0+A_([-.2,-1.05,-.1]); tube(spl([P0,P0+[-.05,-.6,-.7],(1.9,-2.2,.45),(1.2,-2.9,.22),(.2,-2.7,.30),(-.4,-2.55,.62)],70),.085,rub,10); tube(spl([P0+[.35,0,.1],P0+[.4,-.7,-.7],(2.8,-2.4,.4),(2.7,-3.3,.20),(2.0,-3.75,.35)],60),.085,rub,10); BU=ball(rub,4,(.62,.40,.40)); BO=inst(BU,(1.55,-3.85,.44),(0,0,.3))
view=std((-.6,-16.8,8.4),(-.45,-.6,1.55),lens=40,fs=20); cyc.area('sk',(-8,-10,12),(0,-1,0),5,1500,(1,.95,.88))
def press(f):
    if f<14: return 0.
    if f<60: return 218*float(sm((f-14)/46.))**.9
    if f<72: return 218.
    if f<168: return 218-138*(f-72)/96.
    return 80*(1-ss(f,168,186))
def frame(f):
    p=press(f); t=p/218.; tr=0.; beat_=math.exp(-((f%8)/2.2))
    if f>=72 and 113<p<192: tr=5.0*beat_*math.sin(min(1,(192-p)/20.)*np.pi/2)
    NE.rotation_euler=(0,-AN(p+tr),0); r0=1.02+.0*Lg; r_=r0+(.05+.17*t)*(1-np.abs(Lg)**6)+.015*np.sin(Tg*3+Lg*2)-.03*np.sin(np.clip(np.abs(Lg)*2.5,0,1)*np.pi)*t
    base=lambda L,rad,T:(CC0+ax*(L[...,None]*1.12)+rad[...,None]*(np.cos(T)[...,None]*e1+np.sin(T)[...,None]*e2)); rad=r_*(1+.05*Lg); setv(CU,base(Lg,rad,Tg).reshape(-1,3))
    for o,s in zip(HE,(-1,1)): u=np.linspace(0,1,8); Ug,Tq=np.meshgrid(u,np.linspace(0,2*np.pi,NA),indexing='ij'); re=1.02*(1+.05*s)+.05*0+(.0); setv(o,base(np.full_like(Ug,s)+0*Ug,re-.45*Ug,Tq).reshape(-1,3))
    sq=1-.35*abs(math.sin(f*.55)) if 14<f<60 else 1.; BO.scale=(1,sq,sq)
