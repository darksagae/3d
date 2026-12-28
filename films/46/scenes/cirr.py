# the real liver, with stomach and spleen, from the front. 0-60 healthy and calm (frames 0 and 60 match, may be looped); 60-190 it shrinks and turns into lumps, the spleen swells; 150-240 pale fluid fills the belly
exec(open(HERE+'/lib.py').read()); O=organ('gut'); C0=A_([0,-125.,1112]); K=1/33.; r=R3(4); LV,LF=O['liv']; e=empty(); view=std((.3,-17.6,2.6),(0,0,-.95),fs=30)
from scipy.ndimage import gaussian_filter
import bmesh
def refine(V,F,m,n):   # subdivide smoothly for fine lumps
    o=obj(V,F,m); bm=bmesh.new(); bm.from_mesh(o.data); bmesh.ops.remove_doubles(bm,verts=bm.verts,dist=1e-4); bmesh.ops.subdivide_edges(bm,edges=bm.edges,cuts=n,use_grid_fill=True,smooth=.6); bmesh.ops.recalc_face_normals(bm,faces=bm.faces); bmesh.ops.triangulate(bm,faces=bm.faces); bm.to_mesh(o.data); bm.free(); o.data.polygons.foreach_set('use_smooth',np.ones(len(o.data.polygons),bool)); V=np.zeros(len(o.data.vertices)*3); o.data.vertices.foreach_get('co',V); return o,V.reshape(-1,3)
P0=(LV-C0)*K; lm=vmat('livv',rough=.34,bump=.10,ns=3,coat=.5,mott=.10); L_,V0=refine(P0,LF,lm,2); a_=L_.data.color_attributes.new('c','FLOAT_COLOR','POINT'); L_.parent=e
N=np.zeros(len(V0)*3); L_.data.vertices.foreach_get('normal',N); N=N.reshape(-1,3); cen=V0.mean(0)
sd=[V0[r.integers(len(V0))]]; 
for _ in range(9000):   # seeds of the lumps, evenly spread on the surface
    q=V0[r.integers(len(V0))]
    if np.linalg.norm(A_(sd)-q,axis=1).min()>r.uniform(.21,.40): sd.append(q)
T=cKDTree(A_(sd)); d,i_=T.query(V0,k=2); ed=(d[:,1]-d[:,0]); big=R3(3).uniform(.65,1.25,len(sd))[i_[:,0]]; lump=np.sqrt(np.clip(ed/.24,0,1)); groove=np.exp(-(ed/.045)**2); tone=R3(5).uniform(-1,1,len(sd))[i_[:,0]]; mo=nz(V0,2.2,3); mo2=nz(V0,7,4)
base=A_([.47,.135,.095]); base=base[None]*(1+.07*mo+.03*mo2)[:,None]
sick=A_([.60,.31,.15])[None]*(1+.10*tone+.05*mo2)[:,None]; sick=paint(sick,groove*.9,(.74,.58,.46))
sm_=F_('sto',(.84,.46,.40),bump=.4,nscale=2.2,coat=.45,mottled=.2); du=F_('duo',(.80,.52,.42),bump=.4,nscale=2.2,coat=.4); sp=F_('spl',(.40,.12,.20),bump=.25,coat=.4); OB={}
for k,m in (('sto',sm_),('duo',du),('spl',sp)): V,F=O[k]; V=(V-C0)*K; o=obj(V,F,m); o.parent=e; OB[k]=(o,V)
# belly: rounded cavity, bowel, fluid
bw=F_('bwall',(.42,.13,.12),rough=.75,bump=.25,nscale=1.2,mottled=.35,coat=0.); u=np.linspace(-1.25,1.25,90)*np.pi/2; w=np.linspace(-1.2,1.2,120)*np.pi/2; Ug,Wg=np.meshgrid(u,w,indexing='ij'); Bv=np.stack([6.2*np.sin(Ug)*np.cos(Wg)**.35 if False else 6.2*np.sin(Ug),-1.2+5.0*np.cos(Ug)*np.cos(Wg*.75),-1.0+9.5*np.sin(Wg*.8)],-1).reshape(-1,3); obj(Bv,grid(90,120),bw)
def bowel():
    P=[]; q=R3(12); R_=8
    for k in range(R_):
        t=np.linspace(-1,1,26)*(1 if k%2==0 else -1); wd=2.75-.10*abs(k-2); z=-2.35-.74*k; P.append(np.column_stack([wd*t,1.0+.65*np.sin(t*4+k*2.1)+.35*(k%2),z+.30*np.sin(t*5.5+k*1.7)]))
    P=np.vstack([P[0][:1]+A_([[0,3.2,.2]])]+P+[P[-1][-1:]+A_([[0,3.2,-.1]])])
    for _ in range(5): P[1:-1]=(P[:-2]+2*P[1:-1]+P[2:])/4
    t=np.linspace(0,1,len(P)); tt=np.linspace(0,1,1500); from scipy.interpolate import CubicSpline
    return CubicSpline(t,P)(tt)
BP=bowel(); tt=np.linspace(0,1,1500); bo=inst(tubedr(BP,.43+.030*np.sin(tt*300)+.03*np.sin(tt*41),F_('bow',(.84,.54,.46),bump=.3,nscale=2.4,coat=.35,mottled=.18),18))
fl=see('asc',(.93,.80,.42),.20,rough=.6,coat=0.); xs=np.linspace(-6.4,6.4,150); zs=np.linspace(0,1,40); ys=np.linspace(-2.6,3.9,50); FX,FZ=np.meshgrid(xs,zs,indexing='ij'); TX,TY=np.meshgrid(xs,ys,indexing='ij'); F1=obj(np.zeros((150*40,3)),grid(150,40),fl); F2=obj(np.zeros((150*50,3)),grid(150,50)[:,::-1],see('asc2',(.96,.88,.58),.34,rough=.12,coat=.6))
def frame(f):
    t=2*np.pi*f/60; s=ss(f,64,186); q=ss(f,150,238); e.rotation_euler=(0,0,.16*math.sin(t)*(1-ss(f,60,76)) if f<=76 else 0); br=.03*math.sin(t*1); e.location=(0,0,br)
    sh=1-.20*s; V=(V0-cen)*A_([sh,sh,sh])+cen+A_([-.10,0,.22])*s; hN=(.15*big*lump-.10*groove)*s; V=V+N*hN[:,None]; lt=np.clip((V0[:,0]-.3)/2,0,1); V=V+(V0-cen)*(lt*.10*s)[:,None]; setv(L_,V); setc(L_,np.clip(base*(1-s)+sick*s,0,1))
    o,V_=OB['spl']; c=V_.mean(0); g=1+.42*s; o.data.vertices.foreach_set('co',((V_-c)*g+c+A_([-.10,-.1,-.42])*s).astype(np.float32).ravel()); o.data.update()
    bo.location=(0,-.1*q,.28*q); lv=-7.6+6.2*q; hz=lambda x,y:lv+.035*np.sin(x*1.6+f*2*np.pi/40)+.03*np.sin(y*2-f*2*np.pi/40)
    top=hz(FX,-2.6); setv(F1,np.stack([FX,np.full_like(FX,-2.6),-9+(top+9)*FZ],-1).reshape(-1,3)); setv(F2,np.stack([TX,TY,hz(TX,TY)],-1).reshape(-1,3))
    for o in (F1,F2): o.hide_render=q<=0
