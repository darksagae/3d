# skin cut open and seen a little from above (0-140): tiny vessels leak at many places (16-110), red spots come up on the surface
exec(open(HERE+'/lib.py').read()); r=R3(17); ZS=1.05; Y0=-1.3
zt=lambda x,y:ZS+.05*np.sin(x*1.3+y)+.03*np.sin(y*2.3)+.02*np.sin(x*4.1)
pap=lambda x:.30+.13*np.sin(x*4.2)*np.abs(np.sin(x*4.2))
def colf(x,z,d):
    P=np.column_stack([x,z]); n=nz(P,3,3); n2=nz(P,9,4); c=np.tile(A_([.42,.25,.17]),(len(x),1))*(1+.06*n2)[:,None]; c=paint(c,d>.05,(.60,.38,.27)); c=paint(c,sm((d-pap(x)+.09)/.03),(.30,.17,.11)); c=paint(c,sm((d-pap(x))/.03),A_([.90,.64,.54])*(1+.05*n[:,None]+.05*np.sin(z*16+2*n+x*2)[:,None])); fat=A_([.95,.80,.46])*(1+.05*n[:,None]); c=paint(c,sm((d-2.75-.12*np.sin(x*1.1))/.05),fat); c=paint(c,(d>2.85)*(np.abs(np.sin(x*2.6+1.3*n))*np.abs(np.sin(z*2.8+1.1*n2))<.10)*.7,(.86,.62,.36)); return c
SP=[]; k=0
while len(SP)<46:   # places of the spots on the surface
    p=(r.uniform(-3.6,3.6),Y0+.12+4.9*r.uniform()**1.2); 
    if all(np.hypot(p[0]-q[0],p[1]-q[1])>.36 for q in SP): SP.append((*p,16+r.uniform(0,86),r.uniform(.10,.21)))
base=[None]
def topf(x,y,z): P=np.column_stack([x,y]); c=np.tile(A_([.40,.235,.16]),(len(x),1))*(1+.05*nz(P,5,2)-.10*np.exp(-(np.abs(np.sin(x*5+1.2*np.sin(y*3)))*np.abs(np.sin(y*5.5+1.1*np.sin(x*2.6))))/.05))[:,None]; base[0]=(x,y,c); return c
O1,O2_=section((-6.2,6.2),zt,-9.5,colf,y=Y0,topf=topf,nx=560,nz_=420,back=5.6,ny=260); 
base1=[None]; me=O1.data; V=np.empty(len(me.vertices)*3); me.vertices.foreach_get('co',V); V=V.reshape(-1,3); d_=zt(V[:,0],V[:,1])-V[:,2]; C1=colf(V[:,0],V[:,2],d_)
# capillary loops and the small vessels that feed them, lying in the cut face
cm=F_('cap',(.80,.16,.13),bump=.2,nscale=5,coat=.4); vm=F_('ven',(.50,.13,.24),bump=.2,nscale=5,coat=.4); LX=[-2.75,-1.65,-.55,.55,1.65,2.75]; zq=lambda x:float(zt(A_([x]),A_([Y0]))[0])
xx=np.linspace(-6.2,6.2,160); tube(np.column_stack([xx,np.full(160,Y0-.02),ZS-1.85+.10*np.sin(xx*1.4)]),.10,cm,12); tube(np.column_stack([xx,np.full(160,Y0-.02),ZS-2.25+.10*np.sin(xx*1.2+1)]),.13,vm,12)
for i,x in enumerate(LX): t=np.linspace(0,1,70); a=np.pi*t; top=zq(x)-.56; P=np.column_stack([x-.17*np.cos(a)*np.where(np.abs(t-.5)<.5,1,1),np.full(70,Y0-.04),ZS-1.85+(top-(ZS-1.85))*np.sin(a)**.45]); P[t>.5,2]-=0; P[:,2]=np.where((t>.9),P[:,2]-(t-.9)*4.,P[:,2]); tube(P,.055,cm,10)
RM=rbcd(.085); LK=[]
for i,x in enumerate(LX): 
    for j in range(26): LK.append((inst(RM),i,j,22+i*7%31+j*2.6,r.normal(0,1,3),r.uniform(0,6,3)))
view=std((.6,-10.9,8.2),(0,.25,-.35),fs=2.4)
def frame(f):
    x,y,c=base[0]; c=c.copy()
    for a,b,t,R in SP: k=ss(f,t,t+30); d=np.hypot(x-a,y-b)+.02*np.sin(9*np.arctan2(y-b,x-a)); c=paint(c,.92*k*sm((R*(.35+.65*k)-d)/.035),(.42,.025,.045))
    setc(O2_,np.clip(c,0,1)); c=C1.copy()
    for i,xl in enumerate(LX):
        t0=22+i*7%31; k=ss(f,t0+6,t0+90); dd=np.hypot((V[:,0]-xl-.17),(V[:,2]-(zq(xl)-.72))*1.2)+.04*np.sin(7*V[:,0]+5*V[:,2]); c=paint(c,.55*k*sm((.42*k-dd)/.16)*(d_>pap(V[:,0])),(.60,.07,.07))
    setc(O1,np.clip(c,0,1))
    for o,i,j,t,v,rt in LK:   # red cells slip out of the loop and stay in the tissue
        d=f-t; x0=LX[i]+.17; z0=zq(LX[i])-.80; u=1-math.exp(-max(0,d)/14.); an=2.4*j; q=.33*((j+.5)/26)**.5; put(o,(x0+q*math.cos(an)*u+.02*v[0],Y0-.09-.03*abs(v[1]),z0+(q*math.sin(an)*.8+.08)*u),rt+u,s=min(1,max(0,d)/5.)+1e-3,hide=d<0)
