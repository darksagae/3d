# real liver (0-140), turning slowly: iron collects in it, it turns brown like rust, then hard and knobbly
O=organ('gut'); C0=A_([-18,-115,1114.]); K=1/19.; V,F=O['liv']; 
import bmesh
bm=bmesh.new(); vs=[bm.verts.new(p) for p in (V-C0)*K]; bm.verts.ensure_lookup_table()
for t in F:
    try: bm.faces.new([vs[i] for i in t])
    except ValueError: pass
bmesh.ops.subdivide_edges(bm,edges=bm.edges[:],cuts=2,use_grid_fill=True,smooth=.6); bmesh.ops.triangulate(bm,faces=bm.faces[:]); bm.verts.ensure_lookup_table(); bm.normal_update(); VV=A_([v.co[:] for v in bm.verts]); NN=A_([v.normal[:] for v in bm.verts]); FF=np.array([[v.index for v in f.verts] for f in bm.faces]); bm.free()
from scipy.spatial import cKDTree
q=R3(4); S=VV[q.choice(len(VV),520,replace=False)]; d,i=cKDTree(S).query(VV,k=2); nod=sm((d[:,1]-d[:,0])/.16); n1=nz(VV,.9,3); n2=nz(VV,3.2,5); n3=nz(VV,9,7); o=cmesh('liver',VV,FF,np.zeros((len(VV),3))+.5,vmat('lv',rough=.36,bump=.18,ns=5,coat=.45)); view=std((.4,-24,2.4),(0,0,-.35),fs=30)
def frame(f):
    o.rotation_euler=(0,0,.10+.24*math.sin(2*np.pi*f/280)); fe=ss(f,10,86); sc=ss(f,72,138); c=np.tile(A_([.46,.125,.085]),(len(VV),1))*(1+.05*n2)[:,None]; w=np.clip(fe*1.5-.35+.22*n1+.10*n3,0,1)*sm(fe/.12); c=paint(c,.85*w,A_([.34,.165,.045])[None]*(1+.10*n3)[:,None]); c=paint(c,.55*sc*(1-nod),(.62,.50,.36)); setc(o,np.clip(c,0,1)); setv(o,VV*(1-.03*sc)+NN*(.13*sc*(nod-.55))[:,None])
