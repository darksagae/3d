# one filter of the kidney in its opened capsule. Clumps of antibody are caught in the loops, then red cells and protein leak out and run into the tubule. 0..220
exec(open(HERE+'/lib.py').read()); r=R3(8); C0=A_([0,0,1.05]); RC=2.75
# capsule: a bowl open to the front, thin walled, drawn out below into the tubule
cp=F_('caps',(.88,.62,.50),bump=.3,nscale=4,coat=.25); ci=F_('capi',(.96,.80,.70),bump=.25,nscale=4,coat=.3); th=np.linspace(0,np.pi*.5,40); ph=np.linspace(0,2*np.pi,160); TH,PH=np.meshgrid(th,ph,indexing='ij')
def bowl(R): 
    x=R*np.cos(TH)*np.cos(PH); z=R*np.cos(TH)*np.sin(PH); y=-.9+R*np.sin(TH)*1.05; k=np.exp(-((PH-1.5*np.pi)/.17)**2)*np.cos(TH)**6; k2=np.exp(-((PH-.5*np.pi)/.20)**2)*np.cos(TH)**6; return (np.stack([x*(1-.0*k),y,z-.62*k+.12*k2],-1).reshape(-1,3)+C0)
obj(bowl(RC),(lambda G_:G_[~((np.abs(PH.ravel()-1.5*np.pi)<.13)&(TH.ravel()<.10))[G_].any(1)])(grid(40,160)),ci); obj(bowl(RC+.16),(lambda G_:G_[~((np.abs(PH.ravel()-1.5*np.pi)<.13)&(TH.ravel()<.10))[G_].any(1)])(grid(40,160)[:,::-1]),cp); p0,p1=bowl(RC)[:160],bowl(RC+.16)[:160]; kk=np.where(np.abs(ph-1.5*np.pi)>.14)[0]; PM=(p0+p1)/2; tube(np.vstack([PM[kk[kk>119]],PM[1:kk[kk<119][-1]+1]]),.105,cp,9)
# tubule: cut open pipe going down from the bottom of the bowl
T_=np.linspace(0,1,70); TX=lambda t:.10*np.sin(t*5); TZ=lambda t:C0[2]-RC-.30-3.4*t; an=np.linspace(0,np.pi,40); Rt=lambda t:.50+.18*np.exp(-t/.05)
for R,m,fl in ((0,ci,1),(.17,cp,-1)): V=np.stack([TX(T_)[:,None]+(Rt(T_)+R)[:,None]*np.cos(an)[None],-.9+(Rt(T_)+R)[:,None]*np.sin(an)[None],np.repeat(TZ(T_)[:,None],40,1)],-1).reshape(-1,3); obj(V,grid(70,40)[:,::fl],m)
for s in (-1,1): tube(np.column_stack([TX(T_)+s*(Rt(T_)+.085),0*T_-.9,TZ(T_)]),.10,cp,9)
ce=ball(F_('cub',(.86,.56,.44),bump=.3,coat=.2),3); nu=ball(F_('nu'),2)
for s in (-1,1):
    for t in np.linspace(.06,.97,12): inst(ce,(TX(t)+s*(Rt(t)+.02),-.92,TZ(t)),s=(.17,.10,.135)); inst(nu,(TX(t)+s*(Rt(t)+.03),-1.01,TZ(t)),s=.055)
# capillary loops: smooth closed walks inside a ball, all starting and ending at the top
from scipy.interpolate import CubicSpline as CS_
top=C0+A_([0,0,RC-.30]); LP=[]; cap=see('cpl',(.94,.46,.38),.27,rough=.3,coat=.5); base=[(-1.55,.2,.55),(-1.25,-.5,-.75),(-.35,-.6,-1.55),(.62,-.55,-1.35),(1.45,-.4,-.45),(1.50,.1,.75),(-.05,-.85,.10),(-.75,.6,-.2),(.75,.7,.1)]
for i,b in enumerate(base):
    b=A_(b); d=b/np.linalg.norm(b); s_=np.cross(d,[.2,1,.3]); s_/=np.linalg.norm(s_); K=[top+[(-.35 if i%2 else -.15),0,0],top*.45+(C0+b*.55)*.55-s_*.42,C0+b-s_*.52,C0+b*1.12+d*.10+[0,-.1*(i%2),0],C0+b+s_*.52,top*.45+(C0+b*.55)*.55+s_*.42,top+[(.35 if i%2 else .15),0,0]]; P=CS_(np.linspace(0,1,7),A_(K))(np.linspace(0,1,130)); LP.append(P); inst(tubedr(P,.265+.03*np.sin(np.linspace(0,25,130)+i),cap,14))
rm=F_('vs',(.72,.10,.08),coat=.4,bump=.3); 
for s,R in ((-1,.34),(1,.25)): q=np.linspace(0,1,40); inst(tubedr(np.column_stack([s*(.22+2.9*q**1.3),-.15+0*q,top[2]-.05+1.15*q**.6]),R,rm,16))
po=F_('pod',(.62,.72,.82),bump=.3,nscale=5,coat=.25)   # foot cells sitting on the loops
for i,P in enumerate(LP):
    for j in (40,66,92): t_=P[j+1]-P[j-1]; t_/=np.linalg.norm(t_); n=A_([.3*math.sin(i+j),-1,.4*math.cos(i*2+j)]); n-=t_*(n@t_); n/=np.linalg.norm(n); q=P[j]+n*.33; inst(ball(po,3,b=.1,seed=i+j),q,s=.135); m_=np.cross(t_,n); [inst(tubedr(np.vstack([q,q+t_*c_*.16+m_*s_*.10+n*.0,P[j]+t_*c_*.32+(m_*s_*.8+n*.65)*.275]),[.055,.04,.022],po,6)) for c_ in (-1,-.35,.35,1) for s_ in (-1,1)]
me=rbcd(.20); RB=[(inst(me),i,u,r.uniform(0,6,3),r.normal(0,.045,3)) for i in range(len(LP)) for u in np.arange(0,1,.055)]
ic=empty; Yv=igY(F_('igg',(.92,.74,.20),coat=.3),.50); agm=blob(F_('icg',(.44,.26,.66),coat=.35),5,.065,2)
def clump(sd): q=R3(sd); e=empty(); inst(agm,par=e); [inst(Yv,q.normal(0,.05,3),q.uniform(0,6,3),par=e) for _ in range(5)]; return e
DP=[]
for i in range(70):
    k=i%len(LP); j=int(r.uniform(18,112)); P=LP[k]; t_=P[j+1]-P[j-1]; t_/=np.linalg.norm(t_); n=A_([r.normal(0,.8),-1,r.normal(0,.8)]); n-=t_*(n@t_); n/=np.linalg.norm(n); DP.append((clump(i),k,j/129.,n,20+80*r.uniform()))
alb=blob(F_('alb',(.96,.84,.42),coat=.3),6,.085,1); LK=[(inst(me if i%5<2 else alb),r.integers(0,len(LP)),r.uniform(.2,.8),r.uniform(),r.normal(0,1,3),r.uniform(0,6,3),i%5<2) for i in range(110)]
wt=ball(see('wat',(.70,.84,.96),.42,rough=.1,coat=.6),2); WA=[(inst(wt),r.integers(0,len(LP)),r.uniform(.2,.8),r.uniform(),r.normal(0,1,3)) for _ in range(60)]
view=std((.4,-13.4,1.6),(0,0,-.25)); at=lambda k,u:A_([np.interp(u*129,np.arange(130),LP[k][:,j]) for j in range(3)])
def fall(k,u,q,v):   # out of the loop, down the bowl, into the tubule
    p=at(k,u); a=p+A_([v[0]*.10,-.45,-.05]); b=A_([.30*v[1],-1.05,C0[2]-RC-.05]); q1=min(q/.18,1); q2=min(max((q-.18)/.42,0),1); q3=max(0,(q-.60)/.40); s2=q2*q2*(3-2*q2); d=b-a; x=p*(1-q1)+a*q1 if q<.18 else a+A_([d[0]*s2,d[1]*s2,d[2]*q2]); return x if q<.60 else A_([TX(q3)+.26*np.tanh(v[1])*1.,-1.05,b[2]-3.6*q3])
def frame(f):
    k=ss(f,70,140)
    for o,i,u,rt,v in RB: t=(u+f/260.)%1; put(o,at(i,t)+v,rt+t*9,s=min(1,20*t,20*(1-t))+1e-3)
    for e,i,uj,n,t0 in DP: g=ss(f,t0-34,t0); u=uj*g; q=at(i,max(u,.01)); put(e,q+n*.25*ss(f,t0-10,t0+4),(uj*6+f*.03*(1-g),uj*20,0),s=1.25*min(1,g*12)+1e-4); hide(e,g<=0)
    for o,i,u,u0,v,rt,isr in LK: g=(f/110.+u0)%1; on=float((f-g*110.)>62+50*((u0*7)%1)); put(o,fall(i,u,g,v),rt+f*.03,s=min(1,9*g,6*(1-g))*(.8 if isr else 1)+1e-4,hide=on<.5)
    for o,i,u,u0,v in WA: g=(f/110.+u0)%1; put(o,fall(i,u,g,v),s=.05*min(1,9*g,6*(1-g))+1e-4)
