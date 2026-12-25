# a sick nerve: two healthy wires with whole coats, and one with a torn coat that fires by itself, up and down. Loop 0-159
exec(open(HERE+'/lib.py').read()); q=R3(7); T_=160; Zs=np.linspace(-6.2,6.2,240)
def ax(x0,y0,ph): return np.column_stack([x0+.16*np.sin(Zs*.55+ph)+.07*np.sin(Zs*1.3+ph*2),y0+.10*np.cos(Zs*.6+ph),Zs])
am=F_('axn',(.94,.78,.42),coat=.35,bump=.15); bad=vmat('axb',rough=.4,bump=.3,ns=5,coat=.35,mott=.1); my=vmat('mye',rough=.36,bump=.16,ns=3.5,coat=.45,mott=.10); cut=F_('myc',(.90,.84,.78),bump=.1)
AX=[ax(-1.55,.25,.4),ax(0,-.35,2.),ax(1.60,.30,3.7)]; [inst(tubedr(K,np.full(240,.17),am,14)) for K in (AX[0],AX[2])]
g_=np.linspace(0,2*np.pi,48); K=AX[1]; rr=.17+.10*np.exp(-(Zs/1.1)**2)*(1+.35*np.sin(Zs*6)); BV=(K[:,None]+rr[:,None,None]*np.stack([np.cos(g_),np.sin(g_),0*g_],-1)[None]).reshape(-1,3); bc=paint(np.tile(A_([.94,.78,.42]),(len(BV),1)),.85*np.exp(-(BV[:,2]/1.5)**2)*(1+.3*nz(BV,3,4)),(.72,.12,.10)); BA=cmesh('bad',BV,grid(240,48),np.clip(bc,0,1),bad)
def coat_(K,a,b,R=.44,torn=0,seed=1):   # one myelin segment, ends rounded; torn: ragged holes and thin
    n=90; z=np.linspace(a,b,n); kx=np.interp(z,Zs,K[:,0]); ky=np.interp(z,Zs,K[:,1]); s=np.linspace(-1,1,n); r=.17+(R-.17)*np.clip(1-np.abs(s)**8,0,1)**.5; g=np.linspace(0,2*np.pi,64); V=np.stack([kx[:,None]+r[:,None]*np.cos(g),ky[:,None]+r[:,None]*np.sin(g),np.repeat(z[:,None],64,1)],-1).reshape(-1,3); F=grid(n,64); col=np.tile(A_([.62,.66,.86]),(len(V),1))*(1+.05*nz(V,3,seed))[:,None]
    if torn: h=nz(V*A_([1,1,.7]),2.6,seed,16)+.35*nz(V,7,seed+3); lim=np.quantile(h,1-torn); col=paint(col,sm((h-lim+.35)/.35),(.78,.46,.44)); F=F[~(h>lim)[F].any(1)]
    cmesh('my',V,F,np.clip(col,0,1),my)
for K_,z0 in ((AX[0],-7.0),(AX[2],-6.2)): [coat_(K_,a,a+1.92,seed=int(a*10)%7+1) for a in np.arange(z0,6.4,2.1)]
[coat_(AX[1],a,a+1.92,torn=t,seed=s,R=r) for a,t,s,r in ((-7.9,0,1,.44),(-5.8,0,2,.44),(-3.7,.22,3,.42),(-1.05,.72,5,.40),(1.75,.25,6,.42),(3.85,0,4,.44),(5.95,0,2,.44))]
deb=blob(F_('deb',(.70,.62,.78),coat=.3),4,.08,3); DB=Bg(deb,20,((-.85,.85),(-1.0,.1),(-1.9,1.9)),5,amp=0.); hl=cyc.area('sp',(0,-1.6,0),(0,0,0),.6,0,(1.,.5,.2)); sp=ball(glow('spk',(1.,.58,.16),2.6),3)
ST=[(4,1),(6,-1),(44,-1),(70,1),(74,-1),(108,1)]; OB=[(inst(sp),t,d) for t,d in ST]; QT=(inst(sp),); view=std((.3,-12.4,1.2),(0,0,-.1),fs=2.6)
def frame(f):
    f=f%T_; e=0
    for o,t,d in OB: u=((f-t)%T_)/52.; z=d*6.4*u; k=0 if u>1 else min(1,u*10); i=float(np.interp(z,Zs,np.arange(240))); j=int(i); put(o,(AX[1][j,0],AX[1][j,1]-.50+.02*0,z),s=.15*k+1e-3,hide=k<.02); e=max(e,(1-ss(u,.0,.55))*ss(u,0,.12) if u<1 else 0)
    hl.data.energy=22+34*e; w=2*np.pi*f/T_
    for i,(o,p,h) in enumerate(DB.o): put(o,p+.10*A_([math.sin(w+h[0]),0,math.cos(w+h[1])]),h[3:]+.3*math.sin(w+h[2]))
    put(QT[0],hide=True)
