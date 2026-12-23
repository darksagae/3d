# arteriole tightens for a moment, then opens wide. 0..160 (last 40 loop)
collagen(110,(-8,8),(1.9,5),(-6,6),4); TV=Tube(n=34,Rc=.40,sp=2.4,q=.92); view=std((.8,-9.6,2.0),(0,0,0))
sm_=F_('smc',(.62,.15,.13),bump=.35,nscale=5,mottled=.25); TH=np.linspace(0,np.pi,40); X0=np.linspace(-6.6,6.6,34); K=[obj(np.zeros((40*9,3)),grid(40,9),sm_) for _ in X0]
def frame(f):
    R=.95*(1-.30*ss(f,4,14)*(1-ss(f,24,34)))+.95*ss(f,30,95); TV.set(lambda x:R+.05*np.sin(x*1.3),f,T=40,v=1+0*R); ph=np.linspace(0,2*np.pi,9)
    for o,x in zip(K,X0): r=np.interp(x,TV.x,TV.Rx)+TV.w+.07; w=.17; V=np.stack([x+w*np.cos(ph)[None]*np.sin(TH)[:,None]**.3,(r+.10*np.sin(ph)[None])*np.sin(TH)[:,None],(r+.10*np.sin(ph)[None])*np.cos(TH)[:,None]],-1).reshape(-1,3); setv(o,V)
