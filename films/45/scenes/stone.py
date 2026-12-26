# inside the gallbladder, opened from the front. Thick bile; dark crystals form, sink, stick together and grow into black stones. 0..200
# MODE=chol: pale cholesterol stones lying in the bile, moving a little. loop 0..119
exec(open(HERE+'/lib.py').read()); CH=os.environ.get('MODE')=='chol'; r=R3(8); view=std((.3,-13.2,1.8),(0,0,-.45),fs=2.8); NU,NZ=260,420
z=np.linspace(-3.55,6.8,NZ); prof=lambda z:np.interp(z,[-3.56,-3.5,-3.3,-2.9,-2.2,-1.2,0,1.2,2.2,3.0,3.8,4.6,6.9],[.02,.55,1.15,1.75,2.3,2.62,2.58,2.2,1.65,1.12,.72,.56,.52]); Rz=prof(z); k_=np.ones(15)/15; Rz[8:-8]=np.convolve(np.pad(Rz,7,mode='edge'),k_,'valid')[8:-8]; cx=lambda z:.55*sm((z-1.5)/4.5)
u=np.linspace(-1.60,1.60,NU); U,Z=np.meshgrid(u,z,indexing='ij'); RR=np.broadcast_to(Rz,U.shape); ET=sm((1.60-np.abs(U))/.15)
n1=nz(np.stack([U*3,Z*1.3],-1).reshape(-1,2),2.2,3).reshape(U.shape); fold=ET*(.05*np.abs(np.sin(U*13+2*n1))+.05*np.abs(np.sin(Z*6+2.2*n1))); q=RR-fold*np.minimum(1,RR)
col=paint(np.broadcast_to(A_([.52,.44,.14]),(U.size,3))*(1+.12*n1.ravel())[:,None],sm((Z.ravel()+3.4)/6)*.45,(.72,.56,.22)); col=paint(col,(fold/.10).ravel()**2*.35,(.80,.70,.34))
S=obj(np.stack([cx(Z)+q*np.sin(U),q*np.cos(U),Z],-1).reshape(-1,3),grid(NU,NZ),vmat('gbl',rough=.25,bump=.2,ns=7,coat=.7,mott=.08)); S.data.color_attributes.new('c','FLOAT_COLOR','POINT'); setc(S,np.clip(col,0,1))
obj(np.stack([cx(Z)+(RR+.34)*np.sin(U),(RR+.34)*np.cos(U),Z],-1).reshape(-1,3),grid(NU,NZ)[:,::-1],F_('gbo',(.36,.44,.26),bump=.3,coat=.4))
i=np.arange(0,NZ,3); pl_=np.vstack([np.c_[cx(z[i])-Rz[i],z[i]][::-1],np.c_[cx(z[i])+Rz[i],z[i]]]); pl_[len(i)-1:len(i)+1,0]*=1.; ds=np.r_[0,np.cumsum(np.linalg.norm(np.diff(pl_,axis=0),axis=1))]; tt=np.linspace(0,ds[-1],420); pl_=np.c_[np.interp(tt,ds,pl_[:,0]),np.interp(tt,ds,pl_[:,1])]; tg=np.gradient(pl_,axis=0); no=np.c_[tg[:,1],-tg[:,0]]/np.linalg.norm(tg,axis=1)[:,None]; no=np.column_stack([np.convolve(np.pad(no[:,j],9,mode='edge'),np.ones(19)/19,'valid') for j in (0,1)]); sgn=1 if (no[0]@A_([-1,0]))>0 else -1
for w0,w1,m in ((0,.10,F_('gmu',(.80,.62,.30),coat=.3)),(.10,.25,F_('gms',(.78,.42,.34),bump=.4)),(.25,.36,F_('gse',(.56,.58,.36),bump=.3))): e_=pl_+sgn*no*(w0+w1)/2; tube(np.c_[e_[:,0],0*tt-.02,e_[:,1]],(w1-w0)/2*1.1,m,10)
# liver behind
obj(A_([[-12,3.6,11],[12,3.6,11],[12,3.6,-14],[-12,3.6,-14]]),A_([[0,1,2],[0,2,3]]),F_('lvb',(.34,.13,.10),rough=.7,bump=.35,nscale=2,mottled=.3,coat=.1))
def rock(R,sd,m,fac=0):   # rough black stone, or a smooth stone with flat faces
    v,f=ico(5); s=R3(sd); v=v.copy()
    if fac: 
        for d in fib(fac)+s.normal(0,.12,(fac,3)): d=d/np.linalg.norm(d); h=v@d; k=h>.86; v[k]-=np.outer(h[k]-.86-.10*(h[k]-.86),d)
        v*=(1+.02*nz(v,3,sd))[:,None]
    else: c=fib(26)+s.normal(0,.10,(26,3)); v*=(.80+.24*np.exp(-((v[:,None]-c[None])**2).sum(2).min(1)/.05)+.05*nz(v,6,sd))[:,None]
    return data(v*R,f,m)
flo=lambda x,R:-3.42+.0*x+(1-math.sqrt(max(0,1-(min(abs(x),2.2)/2.45)**2)))*2.1+R*.92
if not CH:
    bm=F_('blk',(.045,.040,.035),rough=.35,bump=.7,nscale=9,coat=.55); bmi=F_('blkc',(.09,.06,.03),rough=.25,coat=.8)
    cr=data(*(lambda v,f:(v*A_([.55,.55,1.3]),f))(*ico(1)),bmi); ST=[(-.95,.72,3),(.42,.84,5),(1.42,.52,8),(-.30,.50,9)]; SO=[]; 
    zp=[flo(-.95,.72),flo(.42,.84),flo(1.42,.52)+.05,-1.62]
    for (x,R,sd),zz in zip(ST,zp): SO.append((inst(rock(R,sd,bm)),A_([x,-.62,zz]),R))
    P=[]
    for i in range(300): j=[0,1,1,0,2,3][i%6]; P.append((inst(cr),A_([r.uniform(-1.9,1.9),r.uniform(-1.0,.2),r.uniform(-2.2,3.4)]),j,r.uniform(),r.uniform(0,6,3),r.uniform(.05,.10),r.normal(0,1,3)))
    def frame(f):
        g=[ss(f,60+8*i,196) for i in range(4)]
        for (o,p,R),k,i in zip(SO,g,range(4)): put(o,p-A_([0,0,R*(1-k**.6)*.75]),(0,.25*i+.15*k,i),s=max(k**.6,1e-3),hide=f<56)
        for o,p0,j,uu,rt,s0,n in P:
            b=8+60*uu; a=ss(f,b,b+26); d=ss(f,b+22,b+85); c,R=SO[j][1],ST[j][1]; e=c+n/np.linalg.norm(n)*A_([1,.8,1])*R*(.25+.5*uu)*(.5+.5*g[j]); x=p0+.07*A_([math.sin(f*.06+rt[0]),0,math.cos(f*.05+rt[1])]); put(o,x*(1-d)+e*d,rt+f*.025*(1-d)*A_([1,1,.4]),s=s0*(a+.6*d)+1e-3,hide=f<b)
else:
    cm=F_('chs',(.90,.78,.46),rough=.3,bump=.18,nscale=5,coat=.6,mottled=.18); cm2=F_('chs2',(.84,.66,.34),rough=.3,bump=.2,coat=.6,mottled=.2)
    D=[(-1.15,.80,4,-2.0),(.45,.88,6,-2.42),(1.62,.62,8,-1.42),(-.28,.60,9,-1.05),(.92,.60,11,-.92),(-1.55,.50,12,-.62)]; SO=[(inst(rock(R,sd,cm if i%2 else cm2,14)),x,zz,i) for i,(x,R,sd,zz) in enumerate(D)]
    pl=data(A_([[-1,-.05,-.7],[1,-.05,-.7],[1,-.05,.7],[.45,-.05,.7],[.45,-.05,.35],[-1,-.05,.35],[-1,.05,-.7],[1,.05,-.7],[1,.05,.7],[.45,.05,.7],[.45,.05,.35],[-1,.05,.35]]),A_([[0,1,4],[0,4,5],[1,2,3],[1,3,4],[6,10,7],[6,11,10],[7,9,8],[7,10,9],[0,6,7],[0,7,1],[1,7,8],[1,8,2],[2,8,9],[2,9,3],[3,9,10],[3,10,4],[4,10,11],[4,11,5],[5,11,6],[5,6,0]]),F_('chp',(.97,.93,.78),rough=.12,coat=.9,mottled=.03)); PL=[(inst(pl),A_([r.uniform(-1.6,1.6),r.uniform(-1.,-.2),r.uniform(-.2,3.2)]),r.uniform(0,6,3),r.uniform(.07,.13)) for _ in range(34)]
    def frame(f):
        w=2*np.pi*f/120
        for o,x,zz,i in SO: put(o,(x+.03*math.sin(w+i),-.55,zz+.02*math.cos(w+2*i)),(i,.7*i+.05*math.sin(w+i),.4*i))
        for o,p,rt,s in PL: put(o,p+.10*A_([math.sin(w+rt[0]),0,math.cos(w+rt[1])]),rt+A_([.25*math.sin(w+rt[2]),w,0]),s=s)
