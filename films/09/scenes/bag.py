# a bag of blood on its hook, drop after drop falls in the chamber (loop 0-119)
exec(open(HERE+'/lib.py').read()); r=R3(2); cl_=lambda t:min(1.,max(0.,t)); n,m=90,46; t=np.linspace(0,2*np.pi,n,endpoint=False); s=np.linspace(-1,1,m); T,S=np.meshgrid(t,s,indexing='ij')
def pouch(W,H,D,zt=None):   # soft flat bag, thicker below
    e=np.clip(1-np.abs(S)**5,0,1)**.42; x=W*np.sign(np.cos(T))*np.abs(np.cos(T))**.55*e; y=D*np.sign(np.sin(T))*np.abs(np.sin(T))**.9*np.clip(1-np.abs(S)**3,0,1)**.7*(1.05-.38*S); z=S*H; return np.column_stack([x.ravel(),y.ravel(),z.ravel()])
G=np.array([[a*m+b,((a+1)%n)*m+b,((a+1)%n)*m+b+1,a*m+b+1] for a in range(n) for b in range(m-1)]); C0=A_([0,0,2.25]); W,H,D=1.42,1.78,.44
pl=see('plas',(.94,.90,.88),.05,rough=.16,coat=.8); inst(data(pouch(W,H,D),G,pl),C0); seam=F_('sea',(.88,.80,.76),rough=.35,bump=.1,coat=.5); a=np.linspace(0,2*np.pi,120); e_=lambda q,W,H:np.column_stack([W*np.sign(np.cos(q))*np.abs(np.cos(q))**.42,0*q,H*np.sign(np.sin(q))*np.abs(np.sin(q))**.42]); tube(e_(a,W*1.04,H*1.03)+C0,.055,seam,10)
bl=F_('bld',(.40,.012,.018),rough=.22,bump=.04,mottled=.05,coat=.7); V=pouch(W*.93,H*.92,D*.88); V[:,2]=np.minimum(V[:,2],1.22+.02*np.sin(V[:,0]*3)); inst(data(V,G,bl),C0)
lab=F_('lab',(.90,.88,.82),rough=.6,bump=.03,mottled=.03,coat=0); gx,gz=np.meshgrid(np.linspace(-.72,.72,40),np.linspace(-.62,.52,40),indexing='ij'); yy=-D*np.clip(1-np.abs(gx/W)**2.4,0,1)**.62*np.clip(1-np.abs(gz/H)**3,0,1)**.7*(1.05-.38*gz/H)-.035; obj(np.column_stack([gx.ravel(),yy.ravel(),gz.ravel()])+C0,grid(40,40),lab)
mt=F_('met',(.62,.64,.68),rough=.22,bump=.02,mottled=.02,coat=.6); q=np.linspace(0,1.5*np.pi,40); tube(np.vstack([np.column_stack([.16*np.cos(q-np.pi/2*0+np.pi),0*q-.02,4.32+.16*np.sin(q+np.pi)]),]),.05,mt,10); tube(np.column_stack([0*np.linspace(0,1,12),0*np.linspace(0,1,12)-.02,np.linspace(4.46,7.5,12)]),.05,mt,10); [tube(np.column_stack([.17*np.cos(a),0*a-.02,4.14+.10*np.sin(a)]),.035,seam,8)]
for x in (-.55,0,.55): tube(np.column_stack([np.full(8,x),0*np.arange(8.),np.linspace(.62,.10 if x else -.45,8)]),.085,seam,10)
# drip chamber: clear cylinder, blood below, a drop every 40 pictures
CZ=-1.15; th=np.linspace(0,2*np.pi,40)
def lathe(P,mat): P=A_(P); VV=np.vstack([np.column_stack([p[0]*np.cos(th),p[0]*np.sin(th),np.full(40,p[1])]) for p in P]); return data(VV,grid(len(P),40)[:,::-1],mat)
inst(lathe([(.09,.80),(.30,.72),(.36,.55),(.36,-.70),(.28,-.92),(.09,-1.0)],pl),(0,0,CZ)); inst(lathe([(.02,-.10),(.33,-.10),(.335,-.12),(.335,-.70),(.26,-.90),(.07,-1.0)],bl),(0,0,CZ)); inst(lathe([(.085,.95),(.085,.50),(.05,.46)],seam),(0,0,CZ)); tz=np.linspace(CZ-.95,-7,60); tube(np.column_stack([.55*np.sin((tz-CZ+.95)*.55)*sm((CZ-.95-tz)/1.5),0*tz,tz]),.075,bl,10); tube(np.column_stack([.55*np.sin((tz-CZ+.95)*.55)*sm((CZ-.95-tz)/1.5),0*tz,tz]),.115,pl,10)
v,fc=ico(3); DR=[obj(v*.1,fc,bl) for _ in range(2)]; RG=obj(np.zeros((40*8,3)),grid(40,8),bl); ph8=np.arange(8)/7*2*np.pi
view=std((.7,-12.4,1.9),(0,0,.85),fs=1.5)
def frame(f):
    h=(f%40)/40.; g=cl_(h/.62); s=.028+.062*g**.6; hang=1+.7*g**3; fall=cl_((h-.62)/.26); z0=CZ+.44
    z=z0-s*hang*.8 if h<.62 else z0-.12-.40*fall**2; on=h<.88; k=s if h<.62 else .090; W_=v*k*A_([1,1,hang if h<.62 else 1.12]); W_[:,2]+=np.where(v[:,2]>0,v[:,2]**2*k*.6*(1 if h<.62 else .3),0); setv(DR[0],W_+A_([0,0,z])); DR[0].hide_render=not on
    n2=cl_((h-.62)/.3)*.028+1e-3; setv(DR[1],v*n2+A_([0,0,z0-n2*.6])); DR[1].hide_render=h<.62
    u=((h-.86)%1); rr=.05+.75*u; am=.020*math.exp(-u*7)*(1-math.exp(-u*60)); rr=min(rr,.30); setv(RG,np.column_stack([np.repeat((rr*np.cos(th)),8)+np.tile(.022*np.cos(ph8),40)*np.repeat(np.cos(th),8),np.repeat(rr*np.sin(th),8)+np.tile(.022*np.cos(ph8),40)*np.repeat(np.sin(th),8),np.full(320,CZ-.115)+np.tile(am*np.sin(ph8)*1.5,40)]))
