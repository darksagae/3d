# the placenta: mother's blood above, one layer of fused cells, the child's vessel below. A carrier takes immunoglobulin G through in bubbles; immunoglobulin M stays on the mother's side. 0..230 (runs all the time)
exec(open(HERE+'/lib.py').read()); r=R3(5); Y0=-1.05; ZT,ZB=1.35,-.75; X=np.linspace(-5.5,5.5,420); U=np.linspace(0,1,70); Xg,Ug=np.meshgrid(X,U,indexing='ij'); zt=lambda x:ZT+.12*np.sin(x*1.6); zb=lambda x:ZB+.06*np.sin(x*1.1+1)
Zg=zb(Xg)+(zt(Xg)-zb(Xg))*Ug; q=np.column_stack([Xg.ravel(),Zg.ravel()]); n1=nz(q,3,4); n2=nz(q,11,6); c=np.tile(A_([.90,.62,.62]),(len(q),1))*(1+.06*n1[:,None]); c=paint(c,(n2>.45)*.5,(.98,.80,.74)); c=paint(c,Ug.ravel()>.965,(.72,.34,.42)); c=paint(c,Ug.ravel()<.03,(.72,.34,.42)); cmesh('syn',np.stack([Xg,0*Xg+Y0+.03*np.sin(Xg*3+Zg*4),Zg],-1).reshape(-1,3),grid(420,70),np.clip(c,0,1),vmat('sec',rough=.55,bump=.28,ns=5,coat=.12))
Yb=np.linspace(Y0,3.2,40); XX,YY=np.meshgrid(X,Yb,indexing='ij'); obj(np.stack([XX,YY,zt(XX)+.05*np.sin(YY*4+XX*2)-.0*YY],-1).reshape(-1,3),grid(420,40)[:,::-1],F_('syt',(.80,.42,.48),bump=.3,nscale=6)); obj(np.stack([XX,YY,zb(XX)],-1).reshape(-1,3),grid(420,40),F_('syt',(.80,.42,.48)))
mv=tubed([[0,0,0],[.01,0,.12],[-.01,0,.26]],.030,F_('mvl',(.92,.58,.58),coat=.3),7); [inst(mv,(x+r.uniform(-.03,.03),y,float(zt(x))-.02),(0,r.uniform(-.2,.2),0),r.uniform(.8,1.2)) for y in (Y0+.02,Y0+.22,Y0+.45,Y0+.75,Y0+1.1) for x in np.arange(-5.2,5.2,.14)]
nu=ball(F_('nu'),3,(.34,.17,.24),b=.06); [inst(nu,(x,Y0-.02,z),(0,t,0)) for x,z,t in ((-3.4,.25,.2),(-1.15,-.02,-.2),(1.35,.38,.15),(3.3,-.05,-.1),(-2.35,.75,.3),(.35,.9,-.1))]
collagen(30,(-6,6),(-.5,1.5),(-1.75,-1.0),3,r=(.02,.045)); 
# the child's vessel: lining cells of its wall, red cells inside
TV=Tube(x=(-6,6),z=-3.15,y=-.05,wall=.13,n=26,Rc=.44,sp=2.6,q=.75,m=F_('ti3',(.90,.52,.46),bump=.3,coat=.3)); DR=Drift(26,(-7,7),(-.2,3.4),(2.2,5.6),.62,.05)
ygg=igY(s=1.9); ymm=igM(s=1.15); bub=ball(see('ves',(.98,.92,.80),.30,rough=.12,coat=.7),3); fc=beads([[-.10,0,0],[0,0,.05],[.10,0,0],[0,0,-.06]],[.07,.075,.07,.06],F_('fcr',(.30,.62,.74),bump=.2,coat=.4),l=2)
G=[]
for i in range(26): x=-3.4+6.8*((i*11)%26)/25.; x+= .5 if min(abs(x-w) for w in (-3.4,-1.15,1.35,3.3,-2.35,.35))<.3 else 0; G.append((inst(ygg),inst(bub),[inst(fc) for _ in (0,1)],x,i/26.,r.uniform(0,6),r.normal(0,1,3)))
M=[(inst(ymm),r.uniform(-3.4,3.4),r.uniform(2.1,4.6),r.uniform(0,6,3)) for _ in range(9)]
view=std((.4,-13.0,1.1),(0,0,.05))
def frame(f):
    a=2*np.pi*f/120; TV.set(lambda x:.98+.03*np.sin(x*1.3),f,T=60); DR.go(f) if hasattr(DR,'go') else DR.set(f)
    for o,b,F,x,u,ph,v in G:
        q=(f/170.+u)%1; K=[A_([x+1.3*v[0],Y0-.45,4.7+.4*v[2]]),A_([x,Y0-.30,ZT+.62]),A_([x,Y0-.16,ZT-.25]),A_([x+.1*v[1],Y0-.18,.25]),A_([x,Y0-.16,ZB+.28]),A_([x,Y0-.22,ZB-.45]),A_([x+.2,Y0-.30,-2.1]),A_([x+1.6,Y0-.35,-3.1+.3*v[2]])]; U_=[0,.24,.34,.47,.60,.68,.82,1.]
        p=A_([np.interp(q,U_,[k_[j] for k_ in K]) for j in range(3)]); sz=min(1,12*q)*(1-ss(q,.94,1)); put(o,p,(.2*math.sin(ph),ph*(1-ss(q,.14,.26))+3*ss(q,.7,1)+.2*math.sin(q*12),0),max(sz,.001),hide=sz<.01); bs=ss(q,.31,.355)*(1-ss(q,.595,.64)); put(b,p,s=.40*max(bs,.001),hide=bs<.02); fs_=ss(q,.27,.33)*(1-ss(q,.60,.66)); [put(e,p+A_([s_*.15,-.04,-.27]),(0,0,0),max(fs_,.001),hide=fs_<.02) for s_,e in zip((-1,1),F)]
    for o,x,z,t in M: put(o,((x+4.6+9.2*f/480.)%9.2-4.6,Y0-.5,z+.12*math.sin(a+t[0])),(.2*math.sin(a+t[1]),t[2]+.15*math.sin(a),0))
