# a gland cut across: the number of cells grows, the ring gets bigger, folds into itself and the channel becomes narrow. 0..180
r=R3(4); view=std((1.2,-13.8,2.2),(0,0,.1),fs=2.2); collagen(110,(-8,8),(1.2,5),(-6.8,6.8),4); bmm=F_('bmz',(.93,.76,.58),rough=.35,coat=.4); mm=F_('hm',(.66,.36,.42),bump=.35); cc=F_('hc',(.88,.64,.68),rough=.55,coat=.1); nk=F_('hn',(.36,.13,.40),bump=.35); gm=F_('sec',(.94,.80,.62),coat=.4); N0=14
C=[(Cell(.50,10+i,mem=mm,cyt=cc,nucm=nk,nuc=((0,-.34,.36,.30,0),),gran=((gm,9,.05,.08),),l=4,rough=.045,cut=-.42),i) for i in range(N0*2)]; a=np.linspace(0,2*np.pi,240); Yb=np.linspace(-.6,5,16); BK=obj(np.zeros((240*16,3)),grid(16,240),bmm); RIM=[None]; SEC=[inst(ball(gm,3,(1,.7,.8),b=.12,seed=i),(.35*math.cos(i*2.1),.3,.35*math.sin(i*2.1)),s=.10+.05*(i%3)) for i in range(7)]; FA=np.linspace(0,2*np.pi,1441)
def frame(f):
    g=ss(f,26,164); R0=2.0+.72*g; am=1.02*g; rad=lambda q:R0-am*(1-np.cos(5*q+.4))*.5*(1+.25*np.sin(2*q)); Q=np.column_stack([rad(FA)*np.cos(FA),rad(FA)*np.sin(FA)]); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(Q,axis=0),axis=1))]; W=[]
    for i in range(N0): sp=ss(f,30+7.5*((i*5)%N0),58+7.5*((i*5)%N0)); W+=[(2*i,1.,sp),(2*i+1,sp,sp)]
    ws=np.array([w for _,w,_ in W]); ce=(np.cumsum(ws)-ws*.5)/ws.sum(); st=d[-1]/ws.sum()
    for (c,i),q,w in zip(C,ce,ws):
        s=(q*d[-1])%d[-1]; x,z=np.interp(s,d,Q[:,0]),np.interp(s,d,Q[:,1]); s2=(s+.03)%d[-1]; tx,tz=np.interp(s2,d,Q[:,0])-x,np.interp(s2,d,Q[:,1])-z; an=math.atan2(tz,tx); nx,nn=-math.sin(an),math.cos(an); h=.52; c.at((x+nx*h*.92,-.35+.02*(i%2),z+nn*h*.92),(0,-an,0)); c.e.scale=(max(1e-3,st*w*1.06),1,1.06*(.35+.65*w)); hide(c.e,w<=.02)
    P=np.column_stack([np.interp(a/(2*np.pi)*d[-1],d,Q[:,0]),0*a,np.interp(a/(2*np.pi)*d[-1],d,Q[:,1])]); setv(BK,np.concatenate([P+A_([0,y,0]) for y in Yb])); 
    if RIM[0]: bpy.data.objects.remove(RIM[0])
    RIM[0]=tube(P+A_([0,-.6,0]),.07,bmm,10)
