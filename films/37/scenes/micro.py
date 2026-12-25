# a drop of urine seen through the microscope: bent red cells, white cells, a red cell cast, a clear cast. loop 0..119
exec(open(HERE+'/lib.py').read()); r=R3(12); C=A_([0,0,.75]); RV=2.72
def pale(n,c,a,**k): m=see(n,c,a,**k); return m
rm=pale('mrb',(.78,.26,.13),.80,rough=.4,coat=.2); wm=pale('mwb',(.72,.70,.66),.62,rough=.5); nm=pale('mnu',(.36,.33,.42),.70,rough=.6); hy=pale('mhy',(.86,.83,.74),.34,rough=.4); cm=pale('mca',(.70,.40,.24),.42,rough=.5); ep=pale('mep',(.80,.76,.66),.45,rough=.5)
def dys(k):   # red cells bent and torn on their way through the filter
    q=R3(k); V=_Xr.copy(); d=V/np.linalg.norm(V,axis=1)[:,None].clip(1e-6); a=np.arctan2(d[:,1],d[:,0]); f=1+sum(q.uniform(.05,.22)*np.cos(m*a+q.uniform(0,6)) for m in (2,3,5))*.55; b=q.uniform(0,6,3); V[:,:2]*=f[:,None]
    for b_ in b[:1+k%3]: g=np.exp(-((np.angle(np.exp(1j*(a-b_))))/.20)**2); V[:,:2]*=(1+.50*g*(np.hypot(V[:,0],V[:,1])>.55))[:,None]
    return data(V*.265,_Fr,rm)
DY=[dys(k) for k in range(7)]; nr=rbcd(.27,rm); FACE=(math.pi/2,0,0); OB=[]
def far(p,s): return all(np.hypot(p[0]-q[0],p[2]-q[2])>s+q[3] for q in PLC)
PLC=[]; axc=A_([math.cos(.42),0,math.sin(.42)]); 
for t in np.linspace(-2.1,2.1,12): PLC.append((*(C+axc*t+A_([.05,0,-.05])),.62))
hyc=A_([math.cos(-.75),0,math.sin(-.75)]); hc=C+A_([-1.15,0,1.45]); hd=C+A_([1.2,0,-1.55]); 
for t in np.linspace(-.9,.9,6): PLC.append((*(hd+hyc*t),.34))
# red cell cast: a cylinder of protein, packed with red cells
t=np.linspace(-1,1,60); P=C[None]+A_([.05,0,-.05])+axc[None]*(t*2.0)[:,None]+A_([-axc[2],0,axc[0]])[None]*(.13*np.sin(t*2.2))[:,None]; RD=.50*np.clip(1-np.abs(t)**9,.02,1)**.5*(1+.04*np.sin(t*9)); CA=empty(); inst(tubedr(P,RD,cm,22),par=CA); 
nrm=A_([-axc[2],0,axc[0]])
for i in range(120):
    u=r.uniform(-.93,.93); q=r.uniform(-1,1); c=C+A_([.05,0,-.05])+axc*u*2.0+nrm*(.13*math.sin(u*2.2)+q*.36); inst(DY[i%7] if i%2 else nr,c+A_([0,-.33*math.sqrt(max(1-q*q,0))+r.uniform(-.04,.04),0]),(math.pi/2+r.normal(0,.55),r.normal(0,.55),r.uniform(0,6)),.72,par=CA)
t=np.linspace(-1,1,40); inst(tubedr(hd[None]+hyc[None]*(t*.98)[:,None]+A_([.75,0,.7])[None]*(.10*np.sin(t*3))[:,None],.20*np.clip(1-np.abs(t)**8,.02,1)**.5,hy,16))
v,f_=ico(3); wb=data(v*A_([1,.45,1])*(1+.04*nz(v,6,2))[:,None]*.36,f_,wm); lob=[ball(nm,2,(.10,.05,.085)) for _ in range(1)][0]; gr=ball(nm,1,(.016,)*3)
def wbc(p): 
    e=empty(p); inst(wb,par=e); a0=r.uniform(0,6); [inst(lob,(.13*math.cos(a0+k*1.6),-.10,.13*math.sin(a0+k*1.6)),(0,k,0),par=e) for k in range(3)]; [inst(gr,(q*math.cos(a),-.15,q*math.sin(a)),par=e) for q,a in zip(r.uniform(0,.29,22),r.uniform(0,6.28,22))]; return e
for n,mk,s in ((5,'w',.38),(46,'r',.25)):
    c=0
    for _ in range(6000):
        if c>=n: break
        a,q=r.uniform(0,6.28),r.uniform(0,1)**.5*3.3; p=C+A_([q*math.cos(a),r.uniform(-.05,.35),q*math.sin(a)])
        if not far(p,s): continue
        PLC.append((*p,s)); c+=1
        if mk=='w': OB.append((wbc(p),p,r.uniform(0,6,3),0))
        else: OB.append((inst(DY[int(r.integers(7))] if c%4 else nr),p,r.uniform(0,6,3),1))
sq=np.linspace(0,2*np.pi,8)[:-1]; ev=v*A_([1,.12,1])*(1+.16*np.cos(5*np.arctan2(v[:,2],v[:,0])))[:,None]*.62; ec=C+A_([-1.75,.45,-1.35]); eo=inst(data(ev,f_,ep),ec); inst(ball(nm,2,(.10,.05,.09)),(0,-.08,0),par=eo)
# bright field and the black edge of the eyepiece
bg=obj(A_([[-12,3,-14],[12,3,-14],[12,3,14],[-12,3,14]],float),A_([[0,1,2,3]]),glow('field',(.93,.90,.78),.95)); an=np.linspace(0,2*np.pi,181); R2=np.array([RV,RV+.05,14.]); vv=np.stack([C[0]*.8+R2[:,None]*np.cos(an)[None],np.full((3,181),-1.6),C[2]+R2[:,None]*np.sin(an)[None]],-1).reshape(-1,3); bm=glow('blk',(0,0,0),0.); bm.node_tree.nodes['Principled BSDF'].inputs['Roughness'].default_value=1.; bm.node_tree.nodes['Principled BSDF'].inputs['Coat Weight'].default_value=0; bm.node_tree.nodes['Principled BSDF'].inputs['Specular IOR Level'].default_value=0; obj(vv,grid(3,181),bm)
view=std((0,-15.5,.75),(0,0,.45),lens=48,fs=30.,bg=(0,0,0))
def frame(f):
    cy=2*np.pi*f/120.; dx,dz=.20*math.sin(cy),.12*math.sin(cy+1.2)
    for o,p,rt,k in OB: put(o,p+A_([dx*.4+.05*math.sin(cy+rt[0]),0,dz*.4+.05*math.cos(cy+rt[1])]),(math.pi/2+.55*math.sin(rt[0]*3)+.18*math.sin(cy+rt[2]),.5*math.sin(rt[1]*2),rt[2]) if k else (0,.12*math.sin(cy+rt[0]),0))
    CA.location=(dx*.35,0,dz*.35); eo.location=tuple(ec+A_([dx*.4,0,dz*.4]))
