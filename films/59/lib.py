# film 53 kit: real GABA-A receptor (PDB 6HUP), cut membrane, real-shape small molecules
import json; sys.path.insert(0,ROOT+'/s3d'); import mol3d
MOLS=json.load(open(HERE+'/mols.json')); EL=dict(O=(.80,.10,.07),N=(.12,.24,.80),Cl=(.25,.70,.22),F=(.45,.80,.50),S=(.86,.74,.12)); NK=(.46,.50,.74)
def molecule(n,col,s=.16,r=.62,b=.22):   # one mesh, one material slot per element
    q=MOLS[n]; P=A_(q['p'])*s; V=[];F=[];M=[];o=0; mats=[]; els=sorted(set(q['el'])); v0,f0=ico(2)
    for k,e in enumerate(els):
        mats.append(F_(f'{n}_{e}',col if e=='C' else EL[e],rough=.32,bump=.05,mottled=.06,coat=.35))
        for p,x in zip(P,q['el']):
            if x==e: V.append(v0*s*r*(1.0 if e!='Cl' else 1.2)+p); F.append(f0+o); M+=[k]*len(f0); o+=len(v0)
    for i,j in q['b']:
        for a,c in ((i,(P[i]+P[j])/2),(j,(P[i]+P[j])/2)): v,f=kit._cyl_vf(P[a],c,b*s*1.35,8); f=np.vstack([f[:,[0,1,2]],f[:,[0,2,3]]]); V.append(v); F.append(f+o); M+=[els.index(q['el'][a])]*len(f); o+=len(v)
    me=data(np.vstack(V),np.vstack(F),mats[0]); [me.materials.append(m) for m in mats[1:]]; me.polygons.foreach_set('material_index',A_(M,np.int32)); me.update(); return me
def alpha_of(m,a): m.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=float(a)
class Bil:   # two layers of lipids, cut flat at the front; hole(x,y)->bool leaves lipids out
    def __init__(s,x=(-4.2,4.2),y=(-.55,4.6),top=0.,th=1.5,h=.27,r=.135,col=NK,hole=None,par=None,seed=1):
        q=R3(seed); hm=ball(F_(f'bh{col}',col,rough=.38,bump=.12,nscale=8,mottled=.12,coat=.3),2); tm=F_('btl',(.90,.78,.52),rough=.5,coat=.1,bump=.05); s.o=[]
        T=[tubed([[0,0,0],[.03*a,.02,-.16*th],[-.03*a,0,-.31*th],[.04*a,0,-.45*th]],r*.27,tm,6) for a in (-1,1,2)]
        for i,xx in enumerate(np.arange(*x,h)):
            for j,yy in enumerate(np.arange(*y,h*.9)):
                X=xx+(j%2)*h/2
                if hole is not None and hole(X,yy): continue
                for k in (0,1):
                    if k and j>4: continue
                    p=(X+q.normal(0,.015),yy+q.normal(0,.015),top-(th if k else 0)+q.normal(0,.02)); s.o.append((inst(hm,p,s=r,par=par),p))
                    if j<4: [inst(T[int(q.integers(3))],(p[0]+d,p[1],p[2]),(0,np.pi if k else 0,q.uniform(0,6)),par=par) for d in (-.045,.05)]
RK=.042; CHC=dict(A=(.74,.33,.28),D=(.74,.33,.28),B=(.20,.42,.54),E=(.20,.42,.54),C=(.82,.56,.17))
class GabaA:   # front: chain that faces the camera
    def __init__(s,front='D',par=None,k=RK,zt=.62,lod=1.15):
        at=mol3d.parse(ROOT+'/s3d/pdb/6HUP.pdb',chains='ABCDE'); fl=lambda P:A_(P,float)*A_([1,-1,-1]); C={c:fl([a['p'] for a in at if a['ch']==c]) for c in 'ABCDE'}; c0=np.mean([v.mean(0) for v in C.values()],0); c0[2]=np.vstack(list(C.values()))[:,2].max()-68; g=C[front].mean(0)-c0; a=-math.pi/2-math.atan2(g[1],g[0]); R=A_([[math.cos(a),-math.sin(a),0],[math.sin(a),math.cos(a),0],[0,0,1]]); s.W=lambda P:(fl(P)-c0)@R.T*k+A_([0,0,zt+.0]); s.e=empty(); s.e.parent=par; s.c={}
        for c in 'ABCDE':
            v,f=mol3d.surface_iso([a for a in at if a['ch']==c],lod,1.75,.55); m=F_('rc'+c,CHC[c],rough=.42,bump=.16,nscale=5,mottled=.14,coat=.28); V=s.W(v); o=obj(V,f,m); o.parent=s.e; s.c[c]=(o,V,m)
        L=lambda rn,ch:s.W(np.mean([q['p'] for q in mol3d.parse(ROOT+'/s3d/pdb/6HUP.pdb',het=True,resn=[rn],chains=ch)],0)[None])[0]
        s.site=dict(gBA=L('ABU','B'),gED=L('ABU','E'),dzp=L('DZP','D'),tmBA=L('DZP','B'),tmED=L('DZP','E')); q=s.site['tmBA']; r_=np.hypot(*q[:2]); an=lambda c:math.atan2(*(s.c[c][1].mean(0)[[1,0]]))
        def mid(a,b): d=A_([math.cos(an(a))+math.cos(an(b)),math.sin(an(a))+math.sin(an(b))]); d/=np.linalg.norm(d); return A_([d[0]*r_,d[1]*r_,q[2]])
        s.site['bCB']=mid('C','B'); s.site['bAE']=mid('A','E'); s.set(0)
    def set(s,op):   # op 0 closed, 1 open: outer part twists one way, membrane part the other, pore widens (exaggerated)
        for c,(o,V,m) in s.c.items():
            t=np.clip((V[:,2]+.25)/1.0,0,1); th=math.radians(7)*op*(t*2-1)*-1; w=.56*op*(1-t)**1.3+.10*op*t; r=np.hypot(V[:,0],V[:,1])+1e-6; x,y=V[:,0]*(1+w/r),V[:,1]*(1+w/r); cs,sn=np.cos(th),np.sin(th); setv(o,np.column_stack([x*cs-y*sn,x*sn+y*cs,V[:,2]]))
class Bg:    # molecules drifting gently, no loop needed
    def __init__(s,me,n,box,seed=1,sc=1.,amp=.22,avoid=None):
        q=R3(seed); s.o=[]; k=0
        while len(s.o)<n and k<n*400:
            k+=1; p=A_([q.uniform(*b) for b in box])
            if avoid is not None and avoid(p): continue
            s.o.append((inst(me,s=sc),p,q.uniform(0,6.28,6)))
        s.a=amp; s.go(0)
    def pos(s,i,f): _,p,h=s.o[i]; return p+s.a*A_([math.sin(f*.045+h[0]),math.sin(f*.037+h[1]),math.sin(f*.041+h[2])])
    def rt(s,i,f): h=s.o[i][2]; return h[3:]+A_([.02,.013,.017])*f
    def go(s,f): [put(o,s.pos(i,f),s.rt(i,f)) for i,(o,_,_) in enumerate(s.o)]
from scipy.interpolate import PchipInterpolator as _PI
class Shell:   # body of revolution around z, open at the front (y<0 removed), painted cut edge. P: list of (r,z)
    def __init__(s,P,wall=.11,col=(.56,.60,.80),inn=(.74,.72,.86),edge=(.90,.80,.72),n=150,m=64,x0=0,wob=.05,seed=1):
        P=A_(P,float); t=np.linspace(0,1,len(P)); u=np.linspace(0,1,n); r,z=_PI(t,P[:,0])(u),_PI(t,P[:,1])(u); g=np.gradient(np.column_stack([r,z]),axis=0); g/=np.linalg.norm(g,axis=1)[:,None]+1e-9; N=np.column_stack([g[:,1],-g[:,0]]); 
        if (N[:,0]*r).sum()<0: N=-N
        s.r,s.z=r,z; ri,zi=np.clip(r-N[:,0]*wall,0,None),z-N[:,1]*wall; a=np.linspace(0,np.pi,m); mt=vmat('shl',rough=.42,bump=.22,ns=4,coat=.3,mott=.12)
        def rev(r_,z_): 
            R,Z=np.repeat(r_,m),np.repeat(z_,m); A=np.tile(a,n); V=np.column_stack([x0+R*np.cos(A),R*np.sin(A),Z]); return V+np.column_stack([np.zeros(len(V)),wob*R*nz(V,1.1,seed)*np.sin(A)**1,np.zeros(len(V))])
        g_=grid(n,m); s.Vo,s.Vi=rev(r,z),rev(ri,zi); s.co=np.tile(A_(col),(n*m,1)); s.ci=np.tile(A_(inn),(n*m,1)); s.o=cmesh('sho',s.Vo,g_,s.co,mt); s.i=cmesh('shi',s.Vi,g_[:,::-1],s.ci,mt); s.e=[]
        for sg in (1,-1): V=np.stack([np.column_stack([x0+sg*r,0*r-.004,z]),np.column_stack([x0+sg*ri,0*r-.004,zi])],1).reshape(-1,3); s.e.append((cmesh('she',V,grid(n,2) if sg<0 else grid(n,2)[:,::-1],np.tile(A_(edge),(2*n,1)),mt),V,np.tile(A_(edge),(2*n,1))))
    def band(s,z0,w,k,col=(1.,.70,.16)):   # bright band of excitation at height z0
        for o,V,c in [(s.o,s.Vo,s.co),(s.i,s.Vi,s.ci)]+s.e: setc(o,paint(c,k*np.exp(-((V[:,2]-z0)/w)**2),col)); o.data.update()
class Gate:   # simple two-part receptor or channel seen from the side; open(k)
    def __init__(s,p,m1,m2,h=.62,w=.17,par=None,top=.26,rot_=0):
        s.e=empty(p); s.e.parent=par; s.w=w; s.h=[]; s.e.rotation_euler=(0,rot_,0)
        for sg,m in ((-1,m1),(1,m2)): s.h.append((inst(beads([[0,0,top],[.03*sg,-.02,top*.35],[0,0,-h*.35],[.01*sg,.02,-h*.7],[.06*sg,-.05,top*1.3]],[.17,.15,.14,.14,.11],m,l=2),par=s.e),sg))
        s.open(0)
    def open(s,k): [put(o,(sg*(s.w*.62+.13*k),0,0),(0,sg*.16*k,0)) for o,sg in s.h]
class Ves:   # vesicle with its load
    def __init__(s,p,load,nl=9,R=.23,seed=1):
        q=R3(seed); s.p=A_(p,float); s.R=R; s.o=inst(ball(see('vesm',(.86,.80,.62),.42),3,b=.03),p,s=R); s.d=q.normal(0,1,(nl,3)); s.d*=(q.uniform(.2,.62,nl)*R/np.linalg.norm(s.d,axis=1))[:,None]; s.l=[inst(load,s.p+d,q.uniform(0,6,3)) for d in s.d]; s.u=q.uniform(0,1,nl)
def diplo(R=.10,col=(.42,.16,.44),cap=True,seed=1):   # a pair of round bacteria, flat where they meet, in a clear sugar coat
    e=empty(); m=F_(f'dp{col}',col,rough=.35,bump=.2,nscale=10,mottled=.15,coat=.45); me=ball(m,3,(.86,1,1),b=.02); a=inst(me,(-R*.88,0,0),s=R,par=e); b=inst(me,(R*.88,0,0),s=R,par=e)
    if cap: inst(ball(see('capm',(.80,.84,.96),.20,rough=.1,coat=.6),3,(1.75,1.15,1.15)),s=R*1.28,par=e)
    return e
def diplo_me(R=.10,col=(.42,.16,.44),seed=1):   # the same pair as one mesh, cheap to repeat
    v,f=ico(3); return data(np.vstack([v*A_([.86,1,1])*R+A_([-.88*R,0,0]),v*A_([.86,1,1])*R+A_([.88*R,0,0])]),np.vstack([f,f+len(v)]),F_(f'dp{col}',col,rough=.35,bump=.2,nscale=10,mottled=.15,coat=.45))
def shift(e,p,r=None,s=None): e.location=tuple(p); e.rotation_euler=tuple(r) if r is not None else e.rotation_euler; e.scale=(s,)*3 if s is not None else e.scale
