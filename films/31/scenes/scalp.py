# the back of a head seen from close: short dark coiled hair. One round smooth bald patch opens, later two more. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(5); RS=11.; CY=RS-1.   # the head is a large ball, its front at y=-1
sy=lambda x,z:CY-np.sqrt(np.maximum(RS**2-x*x-z*z,1)); nx,nz_=260,360; Xg,Zg=np.meshgrid(np.linspace(-5,5,nx),np.linspace(-7.4,7.4,nz_),indexing='ij'); q=np.column_stack([Xg.ravel(),Zg.ravel()]); c=np.tile(A_([.30,.165,.105]),(len(q),1))*(1+.05*nz(q,1.2,3)[:,None]+.03*nz(q,9,5)[:,None]); cmesh('skin',np.stack([Xg,sy(Xg,Zg)+.0015*nz(q,14,7).reshape(Xg.shape),Zg],-1).reshape(-1,3),grid(nx,nz_),np.clip(c,0,1),vmat('sec',rough=.42,bump=.05,ns=14,coat=.2))
PT=[(A_([-.55,1.35]),1.75,14,92),(A_([1.95,-2.15]),1.10,88,160),(A_([-2.05,-2.75]),.85,112,180)]   # centre, final radius, start, end
hm=F_('coil',(.075,.045,.035),bump=.1,coat=.45,rough=.38); ME=[]
for i in range(7):
    V=[];F=[];k0=0
    for j in range(5):
        t=np.linspace(0,1,46); R=.045+.03*r.uniform(); w=r.uniform(2.2,3.4)*2*np.pi; ph=r.uniform(0,6); d=r.normal(0,.30,2); b=r.uniform(-.09,.09,2); P=np.column_stack([b[0]+d[0]*t*.55+R*np.cos(w*t+ph)*np.minimum(1,t*5),-.52*t*r.uniform(.8,1.15),b[1]+d[1]*t*.55-.10*t*t+R*np.sin(w*t+ph)*np.minimum(1,t*5)]); m=tubedr(P,.0135*(1-.5*t),hm,5); n=len(m.vertices); a_=np.zeros(n*3,np.float32); m.vertices.foreach_get('co',a_); V.append(a_.reshape(-1,3)); F.append(grid(46,6)+k0); k0+=n
    ME.append(data(np.vstack(V),np.vstack(F),hm))
H=[]; sp=.215
for i,z in enumerate(np.arange(-6.9,6.9,sp*.87)):
    for x in np.arange(-4.2,4.2,sp)+(i%2)*sp/2:
        x_=x+r.normal(0,.035); z_=z+r.normal(0,.035); y=float(sy(x_,z_)); t0=None
        for C,R,a,b in PT:
            d=math.hypot(x_-C[0],z_-C[1])/R*(1+.05*math.sin(3*math.atan2(z_-C[1],x_-C[0])+R*5))
            if d<1: t0=a+(b-a)*d**1.3+r.uniform(-5,7)
        o=inst(ME[r.integers(7)],(x_,y,z_),(z_/RS*1.0,r.uniform(0,6.28),-x_/RS*-1.0)); 
        if t0 is not None: H.append((o,A_([x_,y,z_]),t0,A_(o.rotation_euler),r.normal(0,1,3)))
# fine hair openings that stay in the bald skin
pm=ball(F_('pore',(.17,.09,.06),rough=.6),2,(1,.25,1)); 
for o,p,t0,ro_,v in H: inst(pm,p+A_([0,.002,0]),s=.020)
view=std((.5,-13.0,1.0),(0,0,.05))
def frame(f):
    for o,p,t0,ro_,v in H: g=max(0,f-t0)/40.; put(o,p+A_([.25*v[0]*g,-.9*min(1,2*g)-.2*g,-6.2*g**1.7]),ro_+v*1.2*g,hide=p[2]-6.2*g**1.7<-7.6)
