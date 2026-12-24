# spinal cord cut across, back of the cord at the top. Signals go in at the back and out at the front (0-50). Poliovirus comes by the vessels (30-84), enters the motor cells, they swell and burst (92-172);
# feeling still comes in, but on that side no order goes out (180-239)
exec(open(HERE+'/lib.py').read()); r=R3(5); EX,EZ=2.95,2.45
def gm2(x,z):   # grey matter, <0 inside
    q=np.abs(x); P=np.stack([q,0*q,z],-1); d=_ell(P,(.92,0,-.62),(.72,9,.70)); d=smin(d,_cap(P,(.62,0,.0),(1.18,0,1.42),.30,.17),.25); d=smin(d,_cap(P,(0,0,.02),(.7,0,.0),.20,.30),.15); return d+.03*nz(np.stack([x,z],-1),3,2)
na,nr=361,170; Rr,Aa=np.meshgrid(np.linspace(0,1,nr),np.linspace(0,2*np.pi,na),indexing='ij'); dn_=np.minimum(np.abs(((Aa-1.5*np.pi+np.pi)%(2*np.pi))-np.pi),9); up=np.abs(((Aa-.5*np.pi+np.pi)%(2*np.pi))-np.pi); edge=1-.42*np.exp(-(dn_/.055)**2)-.10*np.exp(-(up/.07)**2); X=(Rr*edge*np.cos(Aa)*EX).ravel(); Z=(Rr*edge*np.sin(Aa)*EZ).ravel(); P2=np.column_stack([X,Z]); G=gm2(X,Z)
Y=-.06*(1-sm((G+.02)/.05))+.02*nz(P2,3,4)
def face(red=0.):
    ang=np.arctan2(Z,X); c=np.tile(A_([.90,.80,.66]),(len(X),1))*(1+.05*nz(P2,1.4,5)+.055*np.sin(ang*60+3*nz(P2,1.5,8)))[:,None]; dots=sm((nz(P2,14,6)-.35)/.2); c=paint(c,dots*.18,(.70,.55,.45)); g=1-sm((G+.01)/.035); c=paint(c,g,(.70,.50,.50)); c=c*(1-.06*g*np.clip(nz(P2,9,3),0,1))[:,None]; c=paint(c,np.exp(-(G/.03)**2)*.5,(.56,.36,.36)); c=paint(c,(np.hypot(X,Z-.02)<.055),(.25,.10,.10)); rim=sm((Rr.ravel()-.965)/.02); c=paint(c,rim,(.80,.56,.50))
    if red>0: d=np.hypot((X-.95)/.75,(Z+.62)/.72); c=paint(c,g*red*(1-sm((d-.7)/.5))*.75,(.80,.16,.12)); d=np.hypot((X+.95)/.75,(Z+.62)/.72); c=paint(c,g*red*(1-sm((d-.6)/.5))*.18,(.80,.16,.12))
    return c
FM=vmat('cf',rough=.45,bump=.18,ns=8,coat=.3,mott=.06); FC=cmesh('cf',np.column_stack([X,Y,Z]),grid(nr,na),face(),FM)
yy=np.linspace(0,9,30); Yg,A2=np.meshgrid(yy,np.linspace(0,2*np.pi,na),indexing='ij'); e2=edge[-1][None]; obj(np.stack([e2*np.cos(A2)*EX*1.002,Yg,e2*np.sin(A2)*EZ*1.002],-1).reshape(-1,3),grid(30,na),F_('cs',(.88,.72,.60),bump=.25,nscale=5,mottled=.15,coat=.4))
vs=F_('cvs',(.66,.05,.05),coat=.5); [inst(tubed(np.column_stack([x0+.10*np.sin(yy*1.1+k),yy-.02,z0+0*yy]),ra,vs,12)) for k,(x0,z0,ra) in enumerate(((0,-EZ*.98,.15),(.75,EZ*1.0,.07),(-.8,EZ*.99,.07)))]
ART=[A_([(0,-.10,-2.35),(.02,-.14,-1.75),(.12*s,-.16,-1.25),(.42*s,-.18,-.95),(.72*s,-.18,-.80)]) for s in (1,-1)]
from scipy.interpolate import PchipInterpolator as PI
def sp(P,n=60): P=A_(P,float); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; return PI(d/d[-1],P)(np.linspace(0,1,n))
ARQ=[sp(P) for P in ART]; [inst(tubedr(Q,np.linspace(.085,.035,60),vs,10)) for Q in ARQ]
nv=F_('rt',(.92,.80,.58),bump=.25,coat=.35); FR,BK=[],[]
for s in (1,-1):
    for k in range(3): y=.35+.9*k; inst(tubedr(sp([(s*1.30,y,-2.02),(s*1.85,y+.05,-2.75),(s*2.75,.8+.3*k,-3.05),(s*3.6,1.0,-3.0)]),np.linspace(.10,.12,60),nv,10)); inst(tubedr(sp([(s*1.72,y,1.80),(s*2.35,y+.05,2.35),(s*3.05,.8+.3*k,2.1),(s*3.7,1.,1.2)]),np.linspace(.10,.12,60),nv,10))
    inst(ball(F_('drg',(.90,.70,.50),bump=.4,nscale=9,coat=.3),4,(.42,.34,.30),b=.06),(s*3.08,.9,2.06),(0,s*.45,0))
    FR.append(sp([(s*.95,-.22,-.62),(s*1.12,-.16,-1.3),(s*1.32,-.10,-1.98),(s*1.9,.10,-2.72),(s*2.75,.55,-2.98),(s*3.7,.8,-2.95)])); BK.append(sp([(s*3.7,.75,1.35),(s*3.05,.45,2.02),(s*2.35,.10,2.32),(s*1.72,-.12,1.78),(s*1.20,-.14,1.42),(s*.95,-.14,.75),(s*.82,-.14,.25)]))
    [inst(tubed(Q[:26 if q else 60] if q else Q[28:],.045,nv,8)) for q,Q in ((1,FR[-1]),(0,BK[-1]))]
SV,SF=starcell(3); cm=F_('mnc',(.60,.50,.80),bump=.3,nscale=6,mottled=.12,coat=.4); im=F_('mni',(.62,.26,.42),bump=.4,nscale=6,mottled=.3,coat=.4); SM1=[]
for k in range(3): v,f_=starcell(3+k,5+k); SM1.append((data(v,f_,cm),data(v,f_,im)))
nu=ball(F_('mnn',(.36,.16,.40),coat=.3),3,(.24,.16,.24)); MN=[]; q=((.62,-.42),(1.05,-.28),(1.32,-.62),(1.12,-.98),(.70,-.92),(.94,-.65))
for s in (1,-1):
    for k,(x,z) in enumerate(q): e=empty((s*x,-.24,z)); o=inst(SM1[k%3][0],par=e,s=.165,r=(0,r.uniform(0,6),0)); n=inst(nu,(0,-.105,0),s=.24,par=e); MN.append((e,o,n,s,k,k%3))
SN=[inst(ball(F_('snc',(.86,.62,.44),coat=.3),3,b=.1),(s*x,-.10,z),s=.07) for s in (1,-1) for x,z in ((1.0,.95),(1.12,1.22),(.86,.62),(1.02,.55),(.72,.30),(1.18,1.45))]
PM=polio_me(.050); VI=[]; HIT=[i for i,m in enumerate(MN) if m[3]>0]+[7]
for k in range(300):
    i=HIT[k%len(HIT)]; VI.append((inst(PM),i,k<44,r.uniform(),r.normal(0,1,3),r.uniform(0,6,3)))
DB=[(inst(ball(cm,2,b=.3)),i,r.normal(0,1,3),r.uniform()) for i in HIT for _ in range(9)]; MA=[(macrophage(.20,k+3,l=3),A_([.95+x,-.46,-.62+z])) for k,(x,z) in enumerate(((-.38,.12),(.30,.25),(.15,-.35),(-.22,-.32)))]
so=glow('so',(1.,.88,.42),3.); si=glow('si',(.45,.85,1.),2.4); S1=[(inst(ball(so,2,(.10,)*3)),j,k/2.) for j in (0,1) for k in range(2)]; S2=[(inst(ball(si,2,(.10,)*3)),j,k/2.) for j in (0,1) for k in range(2)]
view=std((2.4,-14.2,3.0),(0,0,-.95),fs=5.,lens=44)
T1=lambda i:104+9*(HIT.index(i))
def frame(f):
    rd=ss(f,80,140)*(1-.5*ss(f,190,235)); setc(FC,face(rd)); FC.data.update()
    for i,(e,o,n,s,k,m) in enumerate(MN):
        if i in HIT: t=T1(i); sw=ss(f,t-26,t); b=ss(f,t,t+20); g=(1+.32*sw)*(1-b); e.scale=(max(g,1e-3),)*3; o.data=SM1[m][1 if f>t-30 else 0]; hide(e,b>.97); e.location[0]=s*q[k][0]+.010*math.sin(f*1.1)*sw*(1-b)
    for o,i,first,u0,v,rt in VI:
        e=MN[i][0]; c=A_([MN[i][3]*q[MN[i][4]][0],-.34,q[MN[i][4]][1]]); t=T1(i); Q=ARQ[0 if MN[i][3]>0 else 1]
        if first:
            t0=26+34*u0; u=float(np.clip((f-t0)/34.,0,1)); w=ss(f,t0+34,t0+50); p=Q[int(u*59)]+A_([0,-.11,0])+.03*v; en=c+A_([.10*v[0],-.05,.10*v[2]]); p=p*(1-w)+en*w; h=f<t0 or f>t+4
            if f<=t0: p=Q[0]
        else: g=ss(f,t-34+22*u0,t-22+22*u0); b=ss(f,t+2,t+44); p=c+A_([.11*v[0],-.07,.11*v[2]])+A_([.42*v[0],-.10*abs(v[1]),.36*v[2]])*b; h=g<=0 or f>t+60+40*u0
        put(o,p,rt+f*.02,.95 if first else .95*max(1e-3,ss(f,t-34+22*u0,t-22+22*u0))*(1-ss(f,t+44+40*u0,t+60+40*u0))+1e-4,hide=h)
    for o,i,v,u0 in DB: t=T1(i); w=(f-t-4)/50.; c=A_([MN[i][3]*q[MN[i][4]][0],-.34,q[MN[i][4]][1]]); k=float(np.clip(w,0,1)); put(o,c+v*A_([.26,.08,.24])*k**.6,v*3,s=.055*(1-.75*k)+1e-3,hide=not 0<w<1.6)
    for c,p in MA: u=ss(f,150,186); c.at(A_([.05,-.4,-1.9])*(1-u)+p*u,(0,.2*math.sin(f*.06+p[0]*5),0),max(1e-3,min(1,u*3))); hide(c.e,u<=0)
    dead=f>134
    for o,j,ph in S1: Q=FR[j]; u=(f/44.+ph+.2*j)%1; p=Q[int(u*59)]+A_([0,-.10,0]); put(o,p,s=max(math.sin(math.pi*u)**.4,1e-3),hide=(j==0 and dead) or u<.02)
    for o,j,ph in S2: Q=BK[j]; u=(f/44.+ph+.1*j)%1; p=Q[int(u*59)]+A_([0,-.10,0]); put(o,p,s=max(math.sin(math.pi*u)**.4,1e-3),hide=u<.02)
    z=ss(f,54,96)*(1-ss(f,178,212)); view((2.4-1.0*z,-14.2+5.4*z,3.0-1.6*z),(.62*z,0,-.95+.02*z))
