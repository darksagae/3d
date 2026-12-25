# the wall folds into rings, eosinophils (two-part nucleus, red grains) crowd in the lining; meat sticks at a ring and saliva stays above it. 0..180
exec(open(HERE+'/lib.py').read()); r=R3(6); view=std((.3,-13.4,1.6),(0,0,-.40),fs=2.8); E=Eso((-9.5,7.2),ns=6); backwall(); z=E.z; Z=E.Z; U=E.U
meat=[lump(50+i,1.,F_('mt%d'%i,c,rough=.5,bump=.7,nscale=7,coat=.4),.16,5,(1,.85,1.25)) for i,c in enumerate(((.46,.22,.14),))]; M=inst(meat[0]); BR=[inst(lump(60+i,1.,F_('mt0'),.2,4)) for i in range(3)]
q=R3(3); ES=[]
for i,p in enumerate(spread(20,((-1.35,1.35),(-5.8,5.6)),.66,8)): c=eosino(.27,70+i); ES.append((c,p[0],p[1],q.uniform(6,62),q.uniform(-.4,.4)))
sv=ball(see('sal',(.86,.94,1.),.50,rough=.05,coat=1.),2); SV=[(inst(sv),q.uniform(-1,1),q.uniform(0,1),q.uniform(.06,.16),q.uniform(-.6,.2)) for _ in range(190)]
ZS=-.55
def frame(f):
    s=ss(f,0,60); w0=1.62-.26*s; ph=(z-ZS)/1.02; ri=np.exp(-((ph-np.round(ph))/.13)**2)*(.10+.32*s)*(1+.25*np.sin(np.round(ph)*2.3)); tight=np.exp(-((z-ZS)/.22)**2)*.24*s; R=w0-ri-tight
    stuck=ss(f,74,100); zb=7.9-(7.9-(ZS+.80))*ss(f,64,100)**1. +.05*math.sin(f*.35)*stuck*(1-ss(f,130,180)*.6); R=np.maximum(R,(.78*np.exp(-((z-zb-.1)/.9)**6)) if f>66 else 0)
    fur=np.zeros_like(U)
    for c in (-1.1,-.55,.05,.6,1.15): fur=np.maximum(fur,np.exp(-((U-c-.05*np.sin(Z*1.3+c*5))/.035)**2))
    q_=R[None]+fur*.09*s*E.ET-E.folds(.03,9); spots=sm((nz(np.stack([U*2,Z],-1).reshape(-1,2),5,21).reshape(U.shape)-.95)/.3)*s; c=paint(E.base(),(s*(.28+.2*E.N1)).ravel(),(.80,.40,.34)); c=paint(c,(fur*s*.6).ravel(),(.62,.24,.22)); c=paint(c,(spots*.8).ravel(),(.96,.92,.82)); c=paint(c,(np.broadcast_to(ri/.42,U.shape)*.35*s).ravel(),(.95,.76,.68)); E.go(q_,c,out=1.62+.47)
    put(M,(0,-.25,zb),(.15,.3+.2*(1-stuck),.2),s=.66,hide=f<64)
    for i,o in enumerate(BR): put(o,((-.45,.42,.05)[i],-.35,zb+(1.0,.92,1.35)[i]),(i,i,0),s=.24,hide=f<64)
    for c,u,zz,b,jy in ES: g=ss(f,b,b+22); Rr=float(np.interp(zz,z,R))-.10-.0*g; c.at(((Rr-.02)*math.sin(u)+.04*math.sin(f*.06+b),Rr*math.cos(u)+.45*(1-g)-.12,zz+.05*math.cos(f*.05+b)),(jy,-u*.5,.05*math.sin(f*.05+b)),sc=g+1e-3); hide(c.e,g<.01)
    lev=ss(f,104,176)*2.9
    for o,x,u,s_,y in SV: t0=100+74*u; t=(f-t0)/16.; zt=zb+.75+2.9*u*.95; zz=zt+(7.8-zt)*(1-min(max(t,0),1))**1.; Rr=float(np.interp(zz,z,R))-.12; put(o,(x*Rr*.93*min(1,.35+t*.65 if t>0 else .35),y*.8,zz+.03*math.sin(f*.1+u*30)),s=s_,hide=t<0)
