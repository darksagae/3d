# a branch of the portal vein inside the liver. Eggs come with the blood and stick (0-60), cells wall one in (56-116), the wall turns to scar, more eggs, thick white cuffs along the vein (116-219); the liver cells stay alive
exec(open(HERE+'/lib.py').read()); r=R3(9); xs=np.linspace(-4.4,4.4,480); zs=np.linspace(-7.2,5.6,640); X,Z=np.meshgrid(xs,zs,indexing='ij'); P2=np.column_stack([X.ravel(),Z.ravel()])
cz=lambda x:.10-.07*x+.12*np.sin(x*.8); RV=lambda x:1.02-.72*sm((np.asarray(x)+1.2)/3.6); WL=.12
# liver cells: jittered grid, nearest and second nearest centre
q=[]; 
for i,x in enumerate(np.arange(-5,5,.46)):
    for z in np.arange(-8,6.4,.50): q.append((x+r.normal(0,.045),z+.25*(i%2)+r.normal(0,.045)))
from scipy.spatial import cKDTree
q=A_(q); kd=cKDTree(q); dd,ii=kd.query(P2,k=2); edge=dd[:,1]-dd[:,0]; rid=ii[:,0]; tone=r.normal(0,1,len(q))[rid]; row=(np.round((q[rid][:,0]+5)/.46).astype(int)%3==0)
C0=np.tile(A_([.70,.36,.27]),(len(P2),1))*(1+.09*tone+.07*nz(P2,7,3))[:,None]; C0=paint(C0,edge<.045,(.46,.17,.14)); sx=np.abs(((P2[:,0]+5+.23)/(.46*3))%1-.5)>.462; C0=paint(C0,sx*1.,(.62,.10,.09)); C0=paint(C0,dd[:,0]<.115,(.36,.14,.30)); C0=paint(C0,dd[:,0]<.045,(.22,.06,.18)); Y0=-1.0-.06*np.sqrt(np.clip(edge/.3,0,1))
vz=np.abs(P2[:,1]-cz(P2[:,0]))-RV(P2[:,0])-WL; portal=1-sm((vz-.16)/.07); C0=paint(C0,portal,(.86,.66,.56))
hole=vz<-.03; G=grid(480,640); SM_=vmat('lvm',rough=.40,bump=.20,ns=9,coat=.40,mott=.06); FC=cmesh('lv',np.column_stack([P2[:,0],Y0,P2[:,1]]),G[~hole[G].any(1)],C0,SM_)
TB=Tube((-7,7),z=0,y=-1.0,wall=WL,n=22,Rc=.24,sp=1.3,q=.86,seed=6)
em=eggmesh(.33,.135,'side',3); LG=[(1.15,-.10),(1.62,.08),(.72,.18),(2.05,-.12),(.30,-.20)]; EV=[(inst(em),x,z,6*k) for k,(x,z) in enumerate(LG)]
GR=[(-.35,-2.15,56),(2.35,1.95,112),(-2.65,2.45,128),(2.55,-2.75,142),(-2.9,-3.6,154),(.55,3.35,164)]   # granulomas: x, z, start
GE=[(inst(em,(0,0,0)),x,z,t) for x,z,t in GR]; CL=[]
for g,(x,z,t) in enumerate(GR):
    n=40 if g==0 else 16
    for k in range(n):
        ring=0 if k<n*.35 else (1 if k<n*.7 else 2); m=[q_ for q_ in range(n) if (0 if q_<n*.35 else (1 if q_<n*.7 else 2))==ring]; a=2*np.pi*m.index(k)/len(m)+ring*.3; w=(.50,.80,1.08)[ring]*(1 if g==0 else .80); C=(macrophage(.21,k%4+3,l=3) if ring==0 else (eos(.165,k%5+2) if (ring==1 or k%2) else lymphocyte(.15,k%4+2,l=3))); CL.append((C,g,a,w,r.uniform(),r.normal(0,1,3)))
view=std((2.0,-13.6,2.4),(0,0,-.65),fs=4.5,lens=44)
wv=np.sin(vz*34+1.2*np.sin(P2[:,0]*3))
def frame(f):
    c=C0.copy(); y=Y0.copy(); sc=ss(f,120,219); w=.16+1.15*sc*(1+.22*np.sin(P2[:,0]*2.1)+.10*np.sin(P2[:,0]*5)); cuff=(1-sm((vz-w)/.10))*sc**.35*(vz>-.05); c=paint(c,cuff,mix((.93,.88,.82),(.76,.68,.64),.5+.5*wv)); y=y-.05*cuff
    for g,(x,z,t) in enumerate(GR):
        d=np.hypot(P2[:,0]-x,(P2[:,1]-z)*.94)*(1+.06*nz(P2,2.,g+3)); s=1 if g==0 else .8; a=ss(f,t,t+34); c=paint(c,a*(1-sm((d-1.05*s)/.16)),(.82,.60,.58)); y=y+.16*a*(1-sm((d-.42*s)/.15)); b=ss(f,t+56,t+118) if g==0 else ss(f,t+30,t+84); fr=b*(1-sm((d-1.30*s)/.10))*sm((d-(1.02-.55*b)*s)/.08); c=paint(c,fr,mix((.93,.88,.82),(.74,.66,.62),.5+.5*np.sin(d*40)))
    setv(FC,np.column_stack([P2[:,0],y,P2[:,1]])); setc(FC,c); FC.data.update()
    for o,x,z,t in EV: 
        u=float(np.clip((f-t)/44.,0,1)); xx=-5.6+(x+5.6)*(1-(1-u)**1.6); put(o,(xx,-1.12,cz(xx)+z*u),(f*.10*(1-u)+x,.9*(1-u)+.35*math.sin(x*7),0),hide=f<t)
    for g,(o,x,z,t) in enumerate(GE): 
        u=ss(f,t-46,t-8); s0=A_([x+.55,-1.10,cz(x+.55)-(.6 if z<0 else -.6)*RV(x+.55)]); p=lerp(s0,(x,-1.16,z),u); put(o,p,(.3,.6+g,0),max(1e-3,ss(f,t-50,t-40)),hide=f<t-50)
    for C,g,a,w,q_,v in CL:
        x,z,t=GR[g]; t0=t+30*q_; u=ss(f,t0,t0+28); b=ss(f,t+58+20*q_,t+110+20*q_) if g==0 else ss(f,t+36+14*q_,t+70+14*q_); e=A_([x+w*math.cos(a),-1.16,z+w*math.sin(a)]); s0=e+A_([1.9*math.cos(a),-.35,1.9*math.sin(a)]); C.at(lerp(s0,e,u),(0,a*2+.1*math.sin(f*.1+a),0),max(1e-3,min(1,u*2.5)*(1-(.95 if w>.7 else .55)*b))); hide(C.e,u<=0 or (w>.7 and b>.97))
    slow=1-.6*ss(f,120,219); 
    TB.set(RV,f if f<120 else 120+(f-120)*.62,cz=cz,T=44); view()
