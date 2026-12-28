# a see-through person from head to hips, in BodyParts3D body coordinates (unit 100 mm; x>0 = patient's left, y<0 = front).
# body shape and mouth after agent 9 (films 64 and 67), diaphragm after agent 5 (film 38). exec after lib.py
from skimage.measure import marching_cubes as _mc
from scipy.interpolate import CubicSpline as CS
def _cap(P,a,b,ra,rb): a,b=A_(a,float),A_(b,float); d=b-a; t=((P-a)@d/(d@d+1e-12)).clip(0,1); return np.linalg.norm(P-a-t[...,None]*d,axis=-1)-(ra+(rb-ra)*t)
def _ell(P,c,r): q=(P-A_(c,float))/A_(r,float); return (np.linalg.norm(q,axis=-1)-1)*min(r)
def smin(a,b,k): h=np.clip(.5+.5*(b-a)/k,0,1); return b*(1-h)+a*h-k*h*(1-h)
def sdfmesh(fn,lo,hi,h):
    n=[int(np.ceil((b-a)/h/4))*4+1 for a,b in zip(lo,hi)]; ax=[a+h*np.arange(m) for a,m in zip(lo,n)]; H=4; C=np.stack(np.meshgrid(*[x[::H] for x in ax],indexing='ij'),-1); D=fn(C.reshape(-1,3)).reshape(C.shape[:3])
    from scipy.ndimage import map_coordinates
    I=np.stack(np.meshgrid(*[np.arange(m)/H for m in n],indexing='ij'),0); F=map_coordinates(D,I.reshape(3,-1),order=1).reshape(n); near=np.abs(F)<h*H*1.5; G=np.stack(np.meshgrid(*ax,indexing='ij'),-1); F[near]=fn(G[near]); V,T,_,_=_mc(F,0.); return V*h+A_(lo),T
def personfn(P):
    S=smin; Q=np.abs(P*[1,0,0])+P*[0,1,1]
    d=_ell(P,(0,-.85,15.78),(.78,1.0,.90)); d=S(d,_ell(P,(0,-1.28,15.02),(.55,.58,.80)),.25); d=S(d,_ell(P,(0,-1.70,15.60),(.44,.15,.13)),.14); d=S(d,_cap(P,(0,-1.82,15.44),(0,-2.10,15.10),.065,.105),.09); d=S(d,_ell(P,(0,-1.92,15.04),(.17,.12,.08)),.06)
    d=S(d,_cap(Q,(.44,-.80,14.78),(.06,-1.66,14.40),.15,.17),.18); d=S(d,_ell(P,(0,-1.76,14.42),(.23,.19,.17)),.12); d=S(d,_ell(P,(0,-1.92,14.87),(.23,.12,.07)),.05); d=S(d,_ell(P,(0,-1.88,14.62),(.21,.11,.07)),.05); d=np.maximum(d,-_ell(P,(0,-1.80,14.75),(.19,.30,.020))); d=S(d,_ell(Q,(.78,-.74,15.2),(.07,.20,.31)),.05); d=np.maximum(d,-_ell(Q,(.31,-1.80,15.40),(.15,.14,.085)))
    d=S(d,_cap(P,(0,-.60,14.6),(0,-.66,13.0),.55,.60),.22); d=S(d,_ell(P,(0,-1.14,13.85),(.15,.10,.18)),.14)
    b=_ell(P,(0,-1.04,12.35),(1.58,1.14,1.98)); b=S(b,_cap(Q,(0,-.80,13.45),(1.70,-.80,13.25),.46,.46),.40); b=S(b,_ell(P,(0,-1.02,10.7),(1.40,1.0,1.7)),.4); b=S(b,_ell(P,(0,-.90,9.05),(1.58,1.02,1.15)),.45); b=S(b,_ell(Q,(.72,-1.82,12.75),(.72,.30,.55)),.35); b=S(b,_cap(Q,(.84,-.86,8.6),(.80,-.85,4.7),.84,.52),.30)
    d=S(d,b,.30); a=S(_cap(Q,(1.80,-.80,13.20),(2.48,-.80,10.45),.48,.33),_cap(Q,(2.48,-.80,10.45),(3.08,-1.05,6.0),.36,.20),.12); return S(d,a,.20)
import hashlib
def _cached(name,make):   # the shape is worked out once and kept in the system's temporary folder
    f=f'/tmp/person_{name}_{hashlib.md5(open(HERE+"/person.py","rb").read()).hexdigest()[:10]}.npz'
    if os.path.exists(f): z=np.load(f); return [z[k] for k in z.files]
    r=make(); np.savez(f+'.tmp.npz',*r); os.replace(f+'.tmp.npz',f); return r
SKD=A_([.23,.105,.058]); PIV=A_([0,-.62,13.9])
class Person:
    def __init__(s,C0=(0,-1.0,13.0),k=1.,alpha=.30,lung_alpha=.55,par=None,lo_=6.5,brain=True,lungs=True,mouth=True):
        s.C0=A_(C0,float); s.k=k; s.e=empty(); s.e.parent=par; s.P=[]; s.tl=None
        V,F=_cached('skin',lambda:sdfmesh(personfn,[-3.5,-2.5,6.2],[3.5,.6,17.0],.050)); F=F.astype(np.int64); keep=(V[F][:,:,2]>lo_).all(1); F=F[keep]
        s.skm=vmat('psk',rough=.42,bump=.2,ns=9,coat=.15,mott=.06); s.skm.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=alpha; s.skin=s.add('skin',V,F,np.tile(SKD*1.25,(len(V),1))*(1+.07*nz(V,4,4))[:,None],s.skm)
        lid=F_('lid',tuple(SKD*1.7),rough=.45,bump=.1,mottled=.05,coat=.2); lsh=F_('lsh',tuple(SKD*.45),bump=0); v0,f0=ico(4); t_=np.linspace(-1,1,24)   # closed eyes: lid and lash line
        for g in (1,-1): s.addm(v0*A_([.150,.118,.105])+A_([g*.31,-1.66,15.40]),f0,lid); s.tubem(np.column_stack([g*.31+.125*t_,-1.66-.118*np.sqrt(np.clip(1-(t_*.83)**2-.09,0,1))-.004,15.368+.022*t_**2-.012]),.0085,lsh,6)
        s.BR=[]
        if brain:
            bm=vmat('pbr',rough=.4,bump=.12,ns=6,coat=.35,mott=.08); nt=bm.node_tree; a=nt.nodes.new('ShaderNodeAttribute'); a.attribute_name='g'; p=nt.nodes['Principled BSDF']; nt.links.new(a.outputs['Color'],p.inputs['Emission Color']); p.inputs['Emission Strength'].default_value=1.
            for k_,(v,f) in organ('brain').items():
                if k_=='wm' or 'ven' in k_: continue
                v=A_(v,float)/100.*.94+A_([0,-.05,.93]); st=k_ in('pons','med','mid'); c=np.tile(A_([.82,.54,.48]) if not st else A_([.90,.72,.58]),(len(v),1))*(1+.05*nz(v,20,3))[:,None]; o=s.add('b_'+k_,v,f,c,bm); o.data.color_attributes.new('g','FLOAT_COLOR','POINT'); o.data.color_attributes['g'].data.foreach_set('color',np.tile(np.float32([0,0,0,1]),len(v))); s.BR.append((o,v,k_,c))
            cq=CS([0,.4,.75,1],A_([[0,-.72,14.85],[0,-.60,14.0],[0,-.45,12.6],[0,-.42,9.6]]))(np.linspace(0,1,90)); s.cord=cq; s.tubem(cq,.075*np.sqrt(np.clip((1-np.linspace(0,1,90))*9,.004,1)),F_('cord',(.90,.76,.62),bump=.1))
        if mouth: s.airway()
        s.LG=[]; s.lung_a=lung_alpha
        if lungs: s.chest(lung_alpha)
        s.set(0,0)
    def T(s,P): return (A_(P,float)-s.C0)*s.k
    def bend(s,P,a):   # tilt the head back by a (radians), soft at the neck
        P=A_(P,float); w=a*sm((P[...,2]-13.35)/1.1); c,q=np.cos(w),np.sin(w); y,z=P[...,1]-PIV[1],P[...,2]-PIV[2]; return np.stack([P[...,0],PIV[1]+y*c+z*q,PIV[2]-y*q+z*c],-1)
    def add(s,n,V,F,c,m): o=cmesh(n,s.T(V),F,c,m); o.parent=s.e; s.P.append((o,A_(V,float))); return o
    def addm(s,V,F,m): o=obj(s.T(V),F,m); o.parent=s.e; s.P.append((o,A_(V,float))); return o
    def tubem(s,P,r,m,g=12):
        me=tubedr(A_(P),np.broadcast_to(r,(len(P),)).astype(float).copy(),m,g); V=np.zeros(len(me.vertices)*3); me.vertices.foreach_get('co',V); V=V.reshape(-1,3); o=bpy.data.objects.new('tb',me); scn.collection.objects.link(o); o.parent=s.e; setv(o,s.T(V)); s.P.append((o,V)); return o
    def airway(s):   # nose and mouth join in the throat; walls open towards the patient's left (+x)
        pk=F_('gul',(.84,.36,.34),rough=.25,bump=.25,nscale=10,coat=.7); s.AN={}
        def sweep(KP,R,m=150,lo=.95):
            KP=A_(KP); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(KP,axis=0),axis=1))]; t=np.linspace(0,1,m); C=CS(d/d[-1],KP); Y=C(t); T=C(t,1); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.column_stack([-T[:,1],T[:,0]]); an=np.linspace(lo,2*np.pi-lo,44); r=np.interp(t,np.linspace(0,1,len(R)),R); x=r[:,None]*np.cos(an)[None]*-1*-1; q=r[:,None]*np.sin(an)[None]; V=np.stack([x,Y[:,0:1]+N[:,0:1]*q,Y[:,1:2]+N[:,1:2]*q],-1).reshape(-1,3); return V,grid(m,44),np.column_stack([0*t,Y])
        V,F,s.mouthP=sweep([(-1.72,14.755),(-1.45,14.79),(-1.08,14.66),(-.96,14.42),(-.94,14.16)],[.06,.15,.18,.17,.15]); s.gul=s.addm(V,F,pk)
        V,F,s.noseP=sweep([(-2.00,15.02),(-1.78,15.16),(-1.40,15.18),(-1.06,15.04),(-.95,14.72),(-.95,14.40)],[.07,.12,.15,.15,.15,.15],lo=1.0); s.nos=s.addm(V,F,F_('nsl',(.80,.42,.38),rough=.3,bump=.25,nscale=9,coat=.6))
        s.air=np.vstack([s.noseP[:-8],A_([[0,-.96,14.25],[0,-.99,14.05]])]); s.tm=F_('ton',(.80,.28,.28),bump=.4,nscale=14,coat=.6); v,f=ico(4); s.tV=v*A_([.22,.42,.14]); s.tF=f; s.ton=obj(s.tV,f,s.tm); s.ton.parent=s.e; s.tong(0)
        v,f=ico(3); s.addm(v*A_([.17,.15,.22])+A_([0,-1.02,13.98]),f,F_('wp',(.82,.66,.56),coat=.4)); s.addm(v*A_([.11,.035,.15])+A_([0,-1.04,14.24]),f,F_('epg',(.90,.60,.50),coat=.5))
    def tong(s,b,side=0.,a=0.):   # b 0 forward .. 1 fallen back on the throat
        w=s.tV; q=w+A_([side,-1.44+.30*b,14.60-.02*b]); q[:,2]-=.16*b*np.clip(w[:,1]/.42,0,1)**2; setv(s.ton,s.T(s.bend(q,a)))
    def chest(s,al):
        O=organ('lungs'); tr=F_('trm',(.92,.80,.70),bump=.3,nscale=3); lm=vmat('plu',rough=.42,bump=.3,ns=3.2,coat=.35,mott=.14); lm.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=al
        for k_,(V,F) in O.items():
            V=A_(V,float)
            if k_ in('tra','bro'): o=obj(s.T(V/100.),F,tr)
            else: o=cmesh('lu',s.T(V/100.),F,np.tile(A_([.86,.50,.46]),(len(V),1))*(1+.06*nz(V,.10,3)-.10*np.clip(nz(V,.22,4),0,9))[:,None],lm)
            o.parent=s.e; s.LG.append((o,V,k_))
        nr,na=60,160; Ug,Ag=np.meshgrid(np.linspace(0,1,nr),np.linspace(0,2*np.pi,na),indexing='ij'); s.dX,s.dY=(Ug*np.cos(Ag)*138).ravel(),(Ug*np.sin(Ag)*88).ravel(); uu,aa=Ug.ravel(),Ag.ravel(); n1=nz(np.column_stack([s.dX,s.dY]),.05,4,24); c=np.tile(A_([.62,.16,.13]),(len(uu),1))*(1+.07*n1)[:,None]; c*=(1+.16*np.sin(aa*95+n1*2)*(uu>.32))[:,None]; c=paint(c,1-sm((uu-.36-.05*np.cos(3*aa))/.10),(.90,.72,.62)); s.dia=cmesh('dia',np.zeros((nr*na,3)),grid(nr,na),np.clip(c,0,1),vmat('dia',rough=.42,bump=.4,ns=5,coat=.35)); s.dia.parent=s.e
    @staticmethod
    def dome(x,y): q=np.clip(np.hypot(x/138.,y/88.),0,1); return np.clip(1-q**2.4,0,1)*(1-.20*np.exp(-(x/24.)**2)*np.clip(1-y/140.,.4,1)+.07*np.exp(-((x+62)/40.)**2))
    def set(s,tilt=0.,br=0.):   # tilt of the head, br 0 breathed out .. 1 breathed in
        if tilt!=s.tl: s.tl=tilt; [setv(o,s.T(s.bend(V,tilt))) for o,V in s.P]
        if s.LG:
            H=78-20*br; ex=1+.035*br
            for o,V,k_ in s.LG:
                W=V.copy()
                if k_ not in('tra','bro'): W[:,2]=1300+(V[:,2]-1300)*(1+.075*br*np.where(V[:,2]<1300,1.25,.35)); W[:,:2]=(V[:,:2]-[0,-105])*(1+.045*br)+[0,-105]; W[:,2]=np.maximum(W[:,2],1106+H*s.dome(W[:,0]/ex,(W[:,1]+98)/ex)+2.5)
                elif k_=='bro': W[:,2]=1310+(V[:,2]-1310)*(1+.045*br)
                setv(o,s.T(s.bend(W/100.,tilt)))
            setv(s.dia,s.T(np.column_stack([s.dX*ex,s.dY*ex-98,1106+H*s.dome(s.dX,s.dY)])/100.))
    def glow_brain(s,fn):   # fn(vertices, part name) -> colour of light per vertex
        for o,V,k_,c in s.BR: o.data.color_attributes['g'].data.foreach_set('color',np.column_stack([fn(V,k_),np.ones(len(V))]).astype(np.float32).ravel()); o.data.update()
