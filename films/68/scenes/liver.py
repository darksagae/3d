# yellow fever in the liver. Blood runs from the top (portal side) to the vein at the bottom. Viruses come (0-70); cells of the middle zone shrink into round red bodies (66-160); bile leaks into the blood (130-239); bleeding (160-239)
exec(open(HERE+'/lib.py').read()); r=R3(9); n1,n2=500,760; xs=np.linspace(-4.2,4.2,n1); zs=np.linspace(-7.4,6.,n2); X,Z=np.meshgrid(xs,zs,indexing='ij'); P2=np.column_stack([X.ravel(),Z.ravel()]); x_,z_=P2.T
from scipy.spatial import cKDTree
SX=[-5.23+1.38*k for k in range(8)]; q=[]
for x0 in SX:
    for i,dx in enumerate((.42,.96)):
        for z in np.arange(-8.2,6.8,.54): q.append((x0+dx+r.normal(0,.03),z+.27*i+r.normal(0,.04)))
q=A_(q); kd=cKDTree(q); dd,ii=kd.query(P2,k=2); edge=dd[:,1]-dd[:,0]; d0=dd[:,0]; rid=ii[:,0]; tone=r.normal(0,1,len(q))[rid]
mid=np.abs(q[:,1]+.35+.25*np.sin(q[:,0]*2)); TD=np.where((mid<2.0)&(r.uniform(size=len(q))<.86),66+22*mid+r.uniform(0,46,len(q)),np.where(r.uniform(size=len(q))<.05,150.,999.)); 
sx=np.min([np.abs(x_-x-.05*np.sin(z_*1.7+x)) for x in SX],0); SN=1-sm((sx-.125)/.03)
vn=np.hypot(x_-.3,(z_+6.9)*1.0)-1.35; pt=np.hypot(x_+1.2,z_-5.6)-1.0; VN=1-sm(vn/.03); PT_=1-sm(pt/.05)
C0=np.tile(A_([.72,.40,.30]),(len(P2),1))*(1+.08*tone+.06*nz(P2,8,3))[:,None]; C0=paint(C0,edge<.05,(.46,.20,.15)); 
can=(np.abs(x_[:,None]-A_([x+.69 for x in SX])[None]).min(1)<.030)*(edge<.09); C0=paint(C0,can,(.34,.52,.12)); C0=paint(C0,d0<.125,(.38,.15,.32)); C0=paint(C0,d0<.05,(.22,.06,.18)); Y0=-1.0-.07*np.sqrt(np.clip(edge/.3,0,1)); C1=C0.copy()
G=grid(n1,n2); FC=cmesh('lv',np.column_stack([x_,Y0,z_]),G,C0,vmat('lvm',rough=.36,bump=.18,ns=9,coat=.45,mott=.05))
rb=rbcd(.105); RB=[(inst(rb),SX[k%6+1],r.uniform(),r.normal(0,1,3)) for k in range(130)]; vm=[flavi_me(.065,seed=k) for k in range(3)]; TG=[i for i in range(len(q)) if TD[i]<140 and abs(q[i,0])<2.9]; VI=[(inst(vm[k%3]),TG[int(r.integers(len(TG)))],r.uniform(),r.normal(0,1,3)) for k in range(70)]
bl=ball(F_('bil',(.62,.66,.06),rough=.2,coat=.8),2,b=.1); BI=[(inst(bl),q[TG[int(r.integers(len(TG)))]],r.uniform(),r.normal(0,1,3)) for _ in range(110)]; HM=[(inst(rb),q[TG[int(r.integers(len(TG)))]],r.uniform(),r.normal(0,1,3)) for _ in range(150)]
view=std((1.6,-13.8,1.8),(0,0,-.6),fs=5,lens=44)
def frame(f):
    a=sm((f-TD)/30.)[rid]; big=.27-.10*a; body=(1-sm((d0-big)/.02)); c=C0.copy(); y=Y0.copy(); on=a>.01
    dk=lerp((.40,.09,.08),(.46,.30,.05),ss(f,190,235)*.5); c=paint(c,a*(1-body),dk); y=y+.34*a*(1-body); red=mix((.80,.22,.17),(.66,.10,.08),np.clip(d0/.18,0,1)); c=paint(c,a*body*.94,red); y=y*(1-a*body)+a*body*(-1.0-np.sqrt(np.clip(big**2-d0**2,0,1))*.75); nu=a*body*(d0<.055*(1-.9*sm((a-.6)/.4))); c=paint(c,nu,(.16,.03,.10))
    yl=ss(f,140,225); c=paint(c,SN*(1-.0*a),lerp((.60,.13,.10),(.72,.48,.06),yl*.55)); y=y*(1-SN)+SN*(-1.0+.50*np.sqrt(np.clip(1-(sx/.155)**2,0,1))); c=paint(c,VN,lerp((.62,.14,.11),(.72,.46,.06),yl*.5)); y=y*(1-VN)+VN*(-1+1.1*np.sqrt(np.clip(-vn/1.35,0,1))); c=paint(c,PT_,(.86,.66,.58)); c=c*(1-.18*yl)+A_([.80,.62,.10])*.18*yl
    setv(FC,np.column_stack([x_,y,z_])); setc(FC,c); FC.data.update()
    for o,x,u,v in RB: z=6.2-13.2*((u+f/170.)%1); put(o,(x+.05*math.sin(z*1.7+x)+.03*v[0],-.98+.05*v[1],z),v*3+f*.04)
    for o,k,u,v in VI:
        t=q[k]; x=min(SX,key=lambda s:abs(s-t[0])); b=(f+22-50*u)/46.; z=lerp(6.4,t[1],sm(np.clip(b/.8,0,1))); w=sm(np.clip((b-.8)/.35,0,1)); s=1-ss(b,1.25,1.5); put(o,(lerp(x,t[0]+.05*v[0],w),-1.10-.08*w,float(z)+.04*v[2]),v+f*.03,max(s,1e-3),hide=b<=0 or s<=.01)
    for o,t,u,v in BI: x=min(SX,key=lambda s:abs(s-t[0])); b=(f-124-62*u)/52.; w=sm(np.clip(b/.4,0,1)); z=t[1]-4.6*max(0,b-.35)**1.2; put(o,(lerp(t[0]+.12*v[0]*.6,x+.04*v[1],w),-1.10,z),s=.050*min(1,max(b,0)*6+.01),hide=b<=0 or b>1.25)
    for o,t,u,v in HM: g=ss(f,158+60*u,172+60*u); an=v[0]*3; put(o,(t[0]+.235*math.cos(an),-1.0-.03*abs(v[1]),t[1]+.235*math.sin(an)),v*3,max(g,1e-3),hide=g<=0)
    z=ss(f,60,130); view((1.6-.6*z,-13.8+2.4*z,1.8-1.2*z),(0,0,-.6+.25*z))
