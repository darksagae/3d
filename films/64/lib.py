# film 64: hand, foot and skin shapes from smooth distance fields; leprosy rods; nerve parts
from skimage.measure import marching_cubes as _mc
def _cap(P,a,b,ra,rb):   # tapering capsule
    a,b=A_(a,float),A_(b,float); d=b-a; t=((P-a)@d/(d@d+1e-12)).clip(0,1); return np.linalg.norm(P-a-t[...,None]*d,axis=-1)-(ra+(rb-ra)*t)
def _ell(P,c,r): q=(P-A_(c,float))/A_(r,float); k=np.linalg.norm(q,axis=-1); return (k-1)*min(r)
def smin(a,b,k): h=np.clip(.5+.5*(b-a)/k,0,1); return b*(1-h)+a*h-k*h*(1-h)
def sdfmesh(fn,lo,hi,h):
    """mesh of fn(P)<0 inside a box; a coarse pass finds the shell, so the fine grid is only computed near the surface"""
    n=[int(np.ceil((b-a)/h/4))*4+1 for a,b in zip(lo,hi)]; ax=[a+h*np.arange(m) for a,m in zip(lo,n)]; H=4; C=np.stack(np.meshgrid(*[x[::H] for x in ax],indexing='ij'),-1); D=fn(C.reshape(-1,3)).reshape(C.shape[:3])
    from scipy.ndimage import zoom,map_coordinates
    I=np.stack(np.meshgrid(*[np.arange(m)/H for m in n],indexing='ij'),0); F=map_coordinates(D,I.reshape(3,-1),order=1).reshape(n); near=np.abs(F)<h*H*1.5; G=np.stack(np.meshgrid(*ax,indexing='ij'),-1); F[near]=fn(G[near]); V,T,_,_=_mc(F,0.); return V*h+A_(lo),T
def rx(a): c,s=math.cos(a),math.sin(a); return A_([[1,0,0],[0,c,-s],[0,s,c]])
def rz_(a): c,s=math.cos(a),math.sin(a); return A_([[c,-s,0],[s,c,0],[0,0,1]])
# hand: wrist at 0, fingers along +z, palm looks to -y, thumb on +x (a right hand seen from the palm)
FING=[((.60,0,1.92),(.95,.57,.44),.205,-.09),((.18,-.03,2.02),(1.04,.66,.46),.21,-.02),((-.24,-.01,1.93),(.96,.61,.46),.20,.05),((-.62,.05,1.72),(.76,.44,.40),.175,.14)]
def joints(flex):   # flex: 4 lists of (knuckle, middle, end) bending in radians, + = towards the palm
    O=[]
    for (b,L,r,sp),fl in zip(FING,flex):
        P=[A_(b,float)]; a=0
        for l,q in zip(L,fl): a+=q; P.append(P[-1]+rz_(0)@A_([math.sin(-sp)*math.cos(a)*l,-math.sin(a)*l,math.cos(a)*l*math.cos(sp)]))
        O.append((P,r))
    return O
REST=[(.12,.18,.10),(.10,.18,.10),(.12,.20,.12),(.14,.22,.12)]
def hand(flex=REST,thumb=0.,waste=0.,h=.042,arm=3.2,tp=None):
    """returns V,F,J ; thumb 0 open .. 1 across the palm; waste 0..1 thin muscles between the bones; J joints"""
    J=joints(flex); T=[A_([.42,-.12,.38]),A_([.98,-.30,1.02]),A_([1.32,-.36,1.58]),A_([1.50,-.40,2.02])]; T2=[A_([.42,-.12,.38]),A_([.80,-.62,.95]),A_([.72,-.92,1.55]),A_([.50,-1.02,1.98])]; T=[p*(1-thumb)+q*thumb for p,q in zip(T,T2)] if tp is None else [A_(p,float) for p in tp]
    def fn(P):
        d=smin(_cap(P,(.27,0,-arm-1),(.22,0,-.1),.50,.27),_cap(P,(-.27,0,-arm-1),(-.24,0,-.1),.50,.27),.30); w=waste
        for (Q,r),x in zip(J,(.30,.10,-.12,-.32)): d=smin(d,_cap(P,(x,.02,.15),Q[0]+[0,.03*0,-.05],.24-.03*w,.235),.16-.09*w)
        d=smin(d,_ell(P,(.02,-.06,1.0),(.62,.20-.05*w,.95)),.2); d=smin(d,_cap(P,(-.42,-.12,.35),(-.60,-.10,1.35),.24-.09*w,.19-.06*w),.18); d=smin(d,_cap(P,(.35,-.16,.35),(.80,-.30,.95),.30-.13*w,.24-.06*w),.2)
        d=smin(d,_cap(P,T[0],T[1],.24,.215),.14); d=smin(d,_cap(P,T[1],T[2],.215,.19),.07); d=smin(d,_cap(P,T[2],T[3],.20,.165),.05)
        if w<.99: d=smin(d,_ell(P,(.62,.02,1.25),(.24*(1-w)+.03,.16*(1-w)+.03,.45)),.22)
        for Q,r in J:
            f=_cap(P,Q[0],Q[1],r*1.13,r*1.0); f=smin(f,_cap(P,Q[1],Q[2],r*1.03,r*.93),.05); f=smin(f,_cap(P,Q[2],Q[3],r*.95,r*.82),.04); f=np.minimum(f,np.linalg.norm(P-Q[1],axis=-1)-r*1.07); d=smin(d,f,.075)
        return d+.007*nz(P,5,2)*.8
    A=np.vstack([np.vstack([q for q in Q]) for Q,_ in J]+[np.vstack(T)]); lo=np.minimum(A.min(0)-.36,[-1.05,-.75,-arm]); hi=np.maximum(A.max(0)+.36,[1.2,.65,2.]); V,F=sdfmesh(fn,lo,hi,h); return V,F,(J,T)
SKD,SKP=A_([.23,.105,.058]),A_([.56,.31,.215])
def normals(V,F): n=np.zeros_like(V); t=np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]); [np.add.at(n,F[:,i],t) for i in range(3)]; return n/(np.linalg.norm(n,axis=1)[:,None]+1e-12)
def handcol(V,F,JT,extra=None):
    """dark skin on the back, paler palm, creases at the joints, nails"""
    J,T=JT; N=normals(V,F); pal=np.zeros(len(V)); c=np.tile(SKD,(len(V),1)); D=[]; segs=[]
    pw=np.clip(-N[:,1]*2.2+.1,0,1)*sm((V[:,2]+1.5)/1.5)
    for i,(Q,r) in enumerate(list(J)+[(T[1:]and T,.2)]):
        for a,b in zip(Q[:-1],Q[1:]): d=b-a; t=((V-a)@d/(d@d)).clip(0,1); D.append(np.linalg.norm(V-a-t[:,None]*d,axis=1)); segs.append((i,a,b))
    D=A_(D); near=D.argmin(0); m=D.min(0)<.30
    for k,(i,a,b) in enumerate(segs):
        u=(b-a)/np.linalg.norm(b-a); side=np.cross(u,[1.,0,0]) if i<4 else A_([.35,-.94,0]); side/=np.linalg.norm(side)+1e-9; side=side if side@A_([0,-1,-.6])>0 or i==4 else -side
        s=(near==k)&m; pw[s]=np.clip((N[s]@side)*2.2+.1,0,1)
    c=c*(1-pw[:,None])+SKP*pw[:,None]
    for Q,r in list(J)+[(T,.2)]:
        for k,q in enumerate(Q[1:-1]):
            u=Q[k+2]-Q[k]; u=u/np.linalg.norm(u); s=(V-q)@u; near_=np.linalg.norm(V-q,axis=1)<r*1.45; cr=np.exp(-(s/.022)**2)+.7*np.exp(-((s-.07)/.016)**2)+.6*np.exp(-((s+.07)/.016)**2); c=c*(1-.42*(cr*near_).clip(0,1))[:,None]
    for (a,b) in (((.35,1.62),(-.75,1.40)),((.72,1.25),(-.55,.95))):   # palm creases
        t=((V[:,0]-a[0])/(b[0]-a[0])); z=a[1]+(b[1]-a[1])*t+.10*np.sin(t*3); c=c*(1-.35*np.exp(-((V[:,2]-z)/.025)**2)*pw*((t>0)&(t<1)))[:,None]
    c=c*(1+.07*nz(V,7,4)+.05*nz(V,20,5))[:,None]; NL=[]
    for i,(Q,r) in enumerate(list(J)+[(T,.2)]):
        a,b=Q[-2],Q[-1]; u=(b-a)/np.linalg.norm(b-a); sd=np.cross(u,[1.,0,0]) if i<4 else A_([-.35,.94,0]); sd=sd/np.linalg.norm(sd); sd=sd if sd@A_([0,1,.6])>0 or i==4 else -sd; w=np.cross(u,sd); q=b+u*r*.10; P=V-q; x,y,zz=P@w,P@u,P@sd
        n=((x/(r*.60))**4+(y/(r*.78))**4<1)&(zz>r*.25)&(zz<r*1.5); c[n]=A_([.66,.40,.32]); n2=n&(y>r*.55); c[n2]=A_([.78,.66,.55]); NL.append((q,u,sd,w,r))
    if extra: c=extra(V,N,c)
    return np.clip(c,0,1),NL
_HM=[None]
def handobj(old,V,F,C,name='hand'):
    if _HM[0] is None: _HM[0]=vmat('skinv',rough=.46,bump=.35,ns=16,coat=.10,mott=.10,ns2=4)
    if old: me=old.data; bpy.data.objects.remove(old); bpy.data.meshes.remove(me)
    return cmesh(name,V,F,C,_HM[0])
# germ: thin, slightly curved rod with a waxy coat
def lep(L=.46,R=.075,bend=.05,col=(.62,.12,.24)): return rodd(L,R,F_(f'lep{col}',col,rough=.38,bump=.22,nscale=12,mottled=.25,coat=.45),bend)
def soft(n,col,alpha,pw=2.5):   # smoke, haze: clear at its edges, never a hard outline
    m=see(n,col,alpha,rough=1.,coat=0); nt=m.node_tree; P=nt.nodes['Principled BSDF']; w=nt.nodes.new('ShaderNodeLayerWeight'); w.inputs[0].default_value=.5; a=nt.nodes.new('ShaderNodeMath'); a.operation='SUBTRACT'; a.inputs[0].default_value=1; p=nt.nodes.new('ShaderNodeMath'); p.operation='POWER'; p.inputs[1].default_value=pw; q=nt.nodes.new('ShaderNodeMath'); q.operation='MULTIPLY'; q.inputs[1].default_value=alpha
    L=nt.links.new; L(w.outputs['Facing'],a.inputs[1]); L(a.outputs[0],p.inputs[0]); L(p.outputs[0],q.inputs[0]); L(q.outputs[0],P.inputs['Alpha']); return m
def basis(o,X,Y,Z,p,s=1.):   # place an object by its three axes
    o.matrix_world=Matrix([[X[i]*s,Y[i]*s,Z[i]*s,p[i]] for i in range(3)]+[[0,0,0,1]])
def sleeve(par,z0=-6,z1=-2.2,col=(.86,.87,.88)):   # cuff of a white coat around the forearm
    t=np.linspace(0,1,50); a=np.linspace(0,2*np.pi,73); Tt,A=np.meshgrid(t,a,indexing='ij'); R=.86+.05*np.sin(Tt*26+3*np.sin(A))+.03*nz(np.stack([Tt*9,A*2],-1).reshape(-1,2),1.4,4).reshape(Tt.shape); X=np.stack([R*1.05*np.cos(A),R*.86*np.sin(A),z1+(z0-z1)*Tt],-1); R2=X[0]*A_([.93,.93,1]); X=np.concatenate([R2[None]+A_([0,0,-.25]),X]); return inst(data(X.reshape(-1,3),grid(51,73),F_('coat_',col,rough=.8,bump=.3,nscale=30,mottled=.06,coat=0)),par=par)
# left foot: leg along +z, toes to +x, big toe on the -y side; drop = angle at the ankle, + = toes fall
TOE=[((2.28,-.56,-1.08),(.46,.42),.235),((2.42,-.20,-1.12),(.44,.32),.155),((2.32,.10,-1.14),(.40,.28),.15),((2.14,.38,-1.15),(.36,.25),.145),((1.88,.64,-1.16),(.33,.22),.145)]
def foot(drop=0.,curl=.15,pit=0.,pc=(2.10,-.50,-1.36),h=.045,leg=5.):
    c,s=math.cos(drop),math.sin(drop); Ry=A_([[c,0,s],[0,1,0],[-s,0,c]]); T=[]
    for (b,L,r) in TOE:
        q=[A_(b)]; a=-.10
        for l in L: a+=curl; q.append(q[-1]+A_([math.cos(a)*l,0,-math.sin(a)*l]))
        T.append((q,r))
    def fn(P0):
        P=P0@Ry; d=_ell(P,(-.66,0,-.98),(.52,.44,.52)); d=smin(d,_cap(P,(-.50,0,-.55),(.45,.0,-.62),.42,.44),.34); d=smin(d,_cap(P,(-.62,0,-1.12),(.7,.12,-1.10),.36,.26),.26); d=smin(d,_cap(P,(-.10,0,-.25),(1.6,-.12,-.86),.50,.27),.32); d=smin(d,_cap(P,(-.55,.26,-1.14),(1.7,.52,-1.16),.27,.20),.25)
        for i,(q,r) in enumerate(T): d=smin(d,_cap(P,(.35,-.28+.14*i,-.62-.06*i),q[0],.27,r*(1.22 if i==0 else 1.15)),.16)
        d=smin(d,_ell(P,(2.1,-.42,-1.16),(.34,.34,.22)),.16); d=smin(d,_ell(P,(1.85,.30,-1.20),(.36,.48,.17)),.18)
        for q,r in T:
            f=smin(_cap(P,q[0],q[1],r*1.02,r*.93),_cap(P,q[1],q[2],r*.98,r*.92),.04); d=smin(d,f,.07)
        for m in ((-.05,-.44,-.02),(-.15,.44,-.12)): d=smin(d,_ell(P,m,(.20,.13,.22)),.14)
        g=_cap(P0,(-.22,0,leg),(-.10,0,.05),.92,.46); g=smin(g,_ell(P0,(-.55,0,3.4),(.72,.80,1.5)),.4); g=smin(g,_cap(P0,(-.58,0,1.7),(-.62*c-.75*s*0,0,-.35),.24,.17),.22); d=smin(d,g,.24)
        if pit>0: d=np.maximum(d,-(_ell(P,pc,(.32*pit**.5,.29*pit**.5,.30*pit))*1.0))
        return d+.006*nz(P,5,2)
    V,F=sdfmesh(fn,[-1.75,-1.15,-3.4] if abs(drop)>.02 else [-1.75,-1.15,-1.7],[3.55,1.2,leg-.4],h); return V,F,(T,Ry)
def footcol(V,F,JT,extra=None):
    T,Ry=JT; P=V@Ry; N=normals(V,F); M=N@Ry; pw=np.clip(-M[:,2]*2.4-.1,0,1)*(P[:,2]<-.75); c=np.tile(SKD,(len(V),1))*(1-pw[:,None])+SKP*1.03*pw[:,None]
    c=c*(1+.07*nz(P,6,4)+.05*nz(P,18,5))[:,None]
    for q,r in T:
        a,b=q[-2],q[-1]; u=(b-a)/np.linalg.norm(b-a); sd=A_([-u[2],0,u[0]]); D=P-(b+u*r*.15); x,y,zz=D[:,1],D@u,D@sd; n=((x/(r*.66))**4+(y/(r*.62))**4<1)&(zz>r*.3)&(zz<r*1.5); c[n]=A_([.66,.42,.33]); c[n&(y>r*.42)]=A_([.76,.66,.55])
    if extra: c=extra(P,M,c)
    return np.clip(c,0,1)
