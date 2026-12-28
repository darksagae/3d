# hands. A sick man's wet hand; the bare hand of the carer takes it (10-50); virus in the fluid finds the small cut (56-104); she goes (106-128), draws on a glove (130-168), and takes the hand again: now it stays outside (176-239)
exec(open(HERE+'/lib.py').read()); r=R3(3); S=1.05
V1,F1,J1=hand([(.42,.42,.25),(.45,.45,.25),(.50,.48,.28),(.52,.50,.28)],thumb=.12,arm=4.4); C1,_=handcol(V1,F1,J1); N1=normals(V1,F1); wet=np.clip(nz(V1,2.4,5)*.5+.5,0,1)*np.clip(-N1[:,1]*2,0,1); C1=paint(C1,wet*.38,(.50,.16,.10)); skw=vmat('skwet',rough=.24,bump=.30,ns=16,coat=.75,mott=.10,ns2=4)
PH=empty(); H1=cmesh('ph',V1,F1,C1,skw); H1.parent=PH; PH.location=(-1.15,.55,-1.75); PH.scale=(S,)*3; PH.rotation_euler=(-.30,math.radians(74),0)
V2,F2,J2=hand([(.62,.55,.30),(.66,.60,.32),(.70,.62,.34),(.72,.64,.34)],thumb=.30,arm=4.4); CUT=A_([.52,.24,1.42]); N2=normals(V2,F2); CUT=V2[np.argmin(np.linalg.norm(V2-CUT,axis=1)-.0)]
def cutf(V,N,c):
    d=V-CUT; u=d@A_([.75,0,.66]); w=d@A_([-.66,0,.75]); k=np.exp(-(u/.20)**4)*np.exp(-(w/(.055*np.sqrt(np.clip(1-(u/.22)**2,.02,1))))**2)*(N[:,1]>0); c=paint(c,np.exp(-(u/.27)**4-(w/.12)**2)*(N[:,1]>0)*.6,(.50,.16,.11)); return paint(c,k,(.62,.02,.015))
C2,_=handcol(V2,F2,J2,cutf); CH=empty(); H2=cmesh('ch',V2,F2,C2,vmat('skinv',rough=.42,bump=.35,ns=16,coat=.18,mott=.10,ns2=4)); H2.parent=CH; CH.scale=(S,)*3
gl=vmat('glv',rough=.30,bump=.18,ns=5,coat=.35,mott=.03); GV=V2+N2*.045; ax2=V2[:,2]; zc=-1.75; kf=(GV[:,2]>zc)[F2].all(1); G2=cmesh('gl',GV,F2[kf],np.tile(A_([.16,.42,.72]),(len(V2),1))*(1+.05*nz(V2,4,3))[:,None],gl); G2.parent=CH; b=np.linspace(0,2*np.pi,60); ring=V2[(np.abs(V2[:,2]-zc)<.03)]; cc=ring.mean(0); an=np.arctan2(ring[:,1]-cc[1],ring[:,0]-cc[0]); o_=np.argsort(an); rg=np.column_stack([np.interp(b-np.pi,an[o_],ring[o_][:,i],period=2*np.pi) for i in range(3)]); rg=rg+(rg-cc)*.10; CUF=inst(tubed(rg-cc,.045,F_('glr',(.13,.36,.64),coat=.35),8),cc,par=CH)
# places on the surfaces in world space
def M4(e): e.rotation_mode='XYZ'; return Matrix.LocRotScale(e.location,e.rotation_euler,e.scale)
def tow(M,p): return A_(M@Vector(p))
fl=see('flu',(.72,.40,.26),.48,rough=.04,coat=1.); fb=ball(fl,3,(1,1,.5),b=.06); idx=np.where((N1[:,1]<-.35)&(V1[:,2]>-2.4)&(V1[:,2]<3.6))[0]; FD=[]
for i in r.choice(idx,70,replace=False): o=inst(fb,V1[i]+N1[i]*.01,Vector(N1[i]).to_track_quat('Z','X').to_euler(),r.uniform(.05,.14),par=PH)
tm=[thread_me(.40,.017,k+1,col=(.95,.66,.16),sc=(1.,.86,.42),hook=k%2==0) for k in range(3)]; idv=r.choice(idx,34,replace=False); VP=[(inst(tm[k%3],par=PH),V1[i]+N1[i]*.09,r.uniform(0,6,3),N1[i]) for k,i in enumerate(idv)]
dors=np.where((np.linalg.norm(V2-CUT,axis=1)<1.0)&(N2[:,1]>.2))[0]; edge=np.where((V2[:,0]>.55)&(V2[:,2]>.9)&(V2[:,2]<1.9)&(np.abs(N2[:,1])<.45)&(V2[:,0]<1.0))[0]; edge=edge if len(edge) else dors
MV=[(inst(tm[k%3],par=CH),V2[r.choice(edge)],V2[r.choice(dors)],r.uniform(),r.uniform(0,6)) for k in range(26)]; SM2=[(inst(fb,par=CH),i,r.uniform(.05,.12),r.uniform()) for i in r.choice(np.r_[edge,dors],34)]
GO=np.where((N2[:,1]>-.1)&(V2[:,2]>-.6)&(V2[:,2]<2.6))[0]; GX=[(inst(tm[k%3],par=CH),GV[i]+N2[i]*.05,r.uniform(),r.uniform(0,6),N2[i]) for k,i in enumerate(r.choice(GO,20,replace=False))]
gx=np.linspace(-8,8,170); gy=np.linspace(-12.5,9,190); gX,gY=np.meshgrid(gx,gy,indexing='ij'); q=np.column_stack([gX.ravel(),gY.ravel()]); obj(np.column_stack([q,-2.75+.13*nz(q,1.1,4)+.07*np.abs(nz(q,2.2,5))]),grid(170,190)[:,::-1],F_('sheet',(.50,.55,.60),rough=.9,bump=.35,nscale=40,mottled=.05,coat=0))
world(col=(.28,.18,.16),k=.8,bg=(.030,.016,.018)); cyc.area('k',(-7,-9,9),(0,0,0),4,1500,(1,.95,.88)); cyc.area('r',(8,6,8),(0,0,0),4,1300,(1,.76,.60)); cyc.area('f',(6,-11,-2),(0,0,0),8,420,(.85,.90,1)); c_=kit.camera(44); c_.data.dof.use_dof=False
HOLD=A_([2.05,-.62,.32]); RH=(math.radians(8),math.radians(126),math.radians(180))
def frame(f):
    a=ss(f,8,50)*(1-ss(f,106,130))+ss(f,176,206); off=A_([3.0,-1.0,3.6])*(1-a); mid=ss(f,112,132)*(1-ss(f,172,196)); put(CH,HOLD+off*(1-mid)+A_([-.15,-.7,2.0])*mid*(1-a)+A_([0,.03*math.sin(f*.1),.03*math.sin(f*.08)]),(RH[0],RH[1]-.25*(1-a)*(1-mid),RH[2])); PH.location=(-1.15,.55,-1.75+.03*math.sin(f*.08))
    g=ss(f,132,168); top=3.9+(zc-3.9)*g; G2.hide_render=g<=.01; X=GV.copy(); low=X[:,2]<top; X[low]=V2[low]-N2[low]*.03; setv(G2,X); Y=V2.copy(); q_=X[:,2]>=top; Y[q_]-=N2[q_]*.05; setv(H2,Y); CUF.hide_render=g<.985
    for o,p,rt,n in VP: put(o,p+n*.02*math.sin(f*.1+rt[0]),rt+.12*math.sin(f*.05+rt[1]))
    for o,s0,s1,q,an in MV:
        t0=50+26*q; u=ss(f,t0,t0+18); w=ss(f,t0+18,t0+34); i=int(np.argmin(np.linalg.norm(V2-lerp(s0,s1,u),axis=1))); p=V2[i]+N2[i]*.06; p=lerp(p,CUT+N2[i]*.02,w); put(o,p,(an,an*2+f*.02,0),max((1-.75*w)*min(1,(f-t0)/5.) if f>t0 else 1e-3,1e-3),hide=f<=t0 or w>.97)
    for o,i,s,q in SM2: u=ss(f,48+20*q,60+20*q)*(1-ss(f,128,146)); put(o,V2[i]+N2[i]*.01,Vector(N2[i]).to_track_quat('Z','X').to_euler(),max(s*u,1e-3),hide=u<=.01)
    for o,p,q,an,n in GX: u=ss(f,200+18*q,210+18*q); put(o,p,(an,an*2,0),max(u,1e-3),hide=u<=.01)
    t=.10*math.sin(2*np.pi*f/240.); z=ss(f,46,70)*(1-ss(f,100,126)); D=13.2-4.2*z; T=lerp((.05,0,-.85),(.55,0,-.75),z); kit.look(c_,(T[0]+D*math.sin(t),-D*math.cos(t),T[2]+1.6),tuple(T))
