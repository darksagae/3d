# small artery cut across: the wall thickens and the opening narrows. 0-20 healthy, 20-160 change, 160-199 loop
r=R3(6); NA=240; NR=70; A0=np.linspace(0,2*np.pi,NA+1); FR=np.linspace(0,1,NR); Fg,Ag=np.meshgrid(FR,A0,indexing='ij'); f_=Fg.ravel(); a_=Ag.ravel(); m=vmat('rg',rough=.45,bump=.16,ns=6,coat=.3,mott=.05); D=cmesh('disc',np.zeros((NR*(NA+1),3)),grid(NR,NA+1),np.zeros((NR*(NA+1),3)),m); inn=F_('ti',(.78,.36,.28),bump=.2,coat=.4); out=F_('to',(.70,.50,.40),bump=.45,nscale=4); g=grid(40,NA+1); IT=obj(np.zeros((40*(NA+1),3)),g,inn); OT=obj(np.zeros((40*(NA+1),3)),g[:,::-1],out)
Rc=.42; me=rbcd(Rc); CB=[(inst(me),r.uniform(0,2*np.pi),math.sqrt(r.uniform(0,1)),j,r.uniform(0,6,3),r.uniform(0,.5)) for j in range(8) for _ in range(9)]
nu=F_('nuc',(.26,.08,.24),bump=.3,coat=.2); en=ball(F_('enn',(.34,.12,.28),bump=.2,coat=.3),3,(.20,.07,.10)); EN=[(inst(en),i/11.*2*np.pi) for i in range(11)]; mn=ball(nu,3,(.21,.05,.055)); MN=[(inst(mn),i/9.*2*np.pi+k*.35,k,r.uniform(-.06,.06)) for k in range(6) for i in range(9)]
nn=nz(np.column_stack([np.cos(a_)*(1+f_),np.sin(a_)*(1+f_)]),3.,4)
collagen(60,(-8,8),(1.5,6),(-8,8),4,r=(.03,.09),col=(.52,.32,.27)); view=std((2.6,-13.4,3.0),(.05,.3,-.05),lens=38,fs=4.); cyc.area('fr',(-2,-9,3),(0,0,0),6,420,(1,.93,.88))
def frame(f):
    k=ss(f,20,160); p=(f%40)/40.; pu=.05*(1-k)*math.sin(2*np.pi*p); Ro=2.78+.10*k; Ri=2.02-1.06*k+pu; w=lambda a:1+.035*np.sin(5*a)*(1-.3*k)+.02*np.sin(11*a+1); T=Ro-Ri
    rr=(Ri+T*f_)*np.where(f_<1,w(a_),w(a_)); P=np.stack([rr*np.cos(a_),0*rr-.02,rr*np.sin(a_)],-1); setv(D,P); ly=1+int(5)*1.; hy=.34*k      # hy: glassy protein layer under the lining
    c=np.tile(A_([.60,.17,.15]),(len(f_),1))*(1+.09*nn)[:,None]; n_l=2.2+3.8*k; q=(f_-.10-hy)/(1-.10-hy-.16); lines=np.abs(np.sin(np.pi*n_l*np.clip(q,0,1)))**.35; c=c*(.62+.38*np.where((q>0)&(q<1),lines,1))[:,None]
    gl=sm((f_-.06)/.03)*(1-sm((f_-.08-hy)/.04))*(k>0); c=paint(c,gl*min(1,k*3),A_([.93,.66,.66])*(1+.03*nn)[:,None]); el=np.exp(-((f_-.085-hy-.012*np.sin(a_*34)*(1-.5*k))/.016)**2); c=paint(c,el*.9,(.93,.74,.34)); c=paint(c,1-sm((f_-.05)/.02),(.86,.46,.38)); c=paint(c,sm((f_-.86)/.03),A_([.82,.66,.56])*(1+.12*np.sin(f_*170+2*np.sin(a_*3)))[:,None]); setc(D,c)
    y=np.linspace(0,5,40); Yg,Bg=np.meshgrid(y,A0,indexing='ij')
    for o,R in ((IT,Ri),(OT,Ro)): q=R*w(Bg); setv(o,np.stack([q*np.cos(Bg),Yg-.02,q*np.sin(Bg)],-1).reshape(-1,3))
    for o,a in EN: R=(Ri-.02)*w(a); put(o,(R*math.cos(a),.10,R*math.sin(a)),(0,-(a+np.pi/2),0))
    for o,a,l,j in MN:
        vis=ss(k,.10+.14*(l-2),.24+.14*(l-2)) if l>1 else 1.; u=.10+hy+(1-.10-hy-.17)*((l+.5)/(2.2+3.8*k) if l<2 else (l+.5)/6.); u=min(u,.80); R=(Ri+T*u)*w(a); put(o,(R*math.cos(a+j),-.045,R*math.sin(a+j)),(0,-(a+j+np.pi/2),0),s=max(1e-3,vis),hide=vis<.01)
    sp=.62; 
    for o,a,q,j,rt,d in CB: y_=5.0-((j+d+(f/40.)*1.)%8)*sp; R=max(.02,Ri-Rc*.80)*q; fade=min(1.,(5.0-y_)*3,(y_+.05)*2.2+.0); put(o,(R*math.cos(a),y_,R*math.sin(a)),rt+y_*.8,s=max(1e-3,fade),hide=fade<=.01)
