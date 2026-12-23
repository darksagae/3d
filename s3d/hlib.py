"""Real adult heart (BodyParts3D, CC BY-SA 2.1 JP) with a position-based beat field; every part moves together. Units: mm*0.1, centred on C0."""
import sys,math,os,time,numpy as np; sys.path.insert(0,'/home/claude/s3d')
import bpy, kit; kit.reset()
import cyc
D=np.load('/home/claude/heart/heart_data.npz'); C0=D['C0']; S=.1; sm=lambda u:(lambda u:u*u*(3-2*u))(np.clip(u,0,1))
AX=D['ax']/np.linalg.norm(D['ax']); mv,tv,pv=[D[k]-C0 for k in('mv','tv','pv')]; apex=D['apex']-C0; base=D['base']-C0
LVB=mv+np.array([-4,-4,2.]); LVA=apex; lax=(LVA-LVB); LL=np.linalg.norm(lax); lax/=LL; ts=(tv-LVB)-((tv-LVB)@lax)*lax; ts/=np.linalg.norm(ts); la=np.array([18.,34,12]); ra=np.array([-30.,4,2])
def field(P):
    """returns (ventricular systole, atrial squeeze) displacement in mm at points P (mm)"""
    q=P-LVB; h=q@lax; u=h/LL; r=q-np.outer(h,lax); rr=np.linalg.norm(r,axis=1)+1e-6; er=r/rr[:,None]; et=np.cross(lax,er)
    w=sm((u+.10)/.28)*(1-.35*sm((u-.75)/.3))                     # squeeze acts below the valve plane
    drop=rr*(.36*(1-sm((rr-15)/23))+.055)    # nearly volume-conserving radial thickening
    side=er@ts; rvw=sm((side+.1)/.6); far=np.clip(rr-30,0,60); rv=rvw*(.27*far)
    lon=13.*(1-sm(np.clip(u,0,1)))*np.where(u<0,1-sm(-u*LL/62),1); tw=np.radians(9*sm(u)-3*(1-sm(np.clip(u*2,0,1))))*np.minimum(rr,35)*w
    V=-er*((drop+rv)*w)[:,None]+lax*lon[:,None]+et*tw[:,None]
    A=np.zeros_like(P); wa=sm((-h+2)/14)*(1-sm((-h-38)/22))
    for c_ in (la,ra): d=c_-P; dd=np.linalg.norm(d,axis=1); A+=d*(.20*np.exp(-(dd/34)**4))[:,None]
    return V,A*wa[:,None]
def timing(ph):
    v=sm((ph-.20)/.27)*(1-sm((ph-.55)/.20)); a=sm((ph-.02)/.11)*(1-sm((ph-.15)/.14)); return float(v),float(a)
def mesh(name,V,F,mats,mi=None,link=True,smooth=True):
    me=bpy.data.meshes.new(name); F=np.asarray(F,np.int32); me.vertices.add(len(V)); me.vertices.foreach_set('co',(V*S).astype(np.float32).ravel()); me.loops.add(F.size); me.loops.foreach_set('vertex_index',F.ravel()); me.polygons.add(len(F)); me.polygons.foreach_set('loop_start',np.arange(0,F.size,3,dtype=np.int32)); me.polygons.foreach_set('loop_total',np.full(len(F),3,np.int32))
    for m in (mats if isinstance(mats,(list,tuple)) else [mats]): me.materials.append(m)
    if mi is not None: me.polygons.foreach_set('material_index',np.asarray(mi,np.int32))
    me.polygons.foreach_set('use_smooth',np.full(len(F),smooth)); me.update(); me.validate(); o=bpy.data.objects.new(name,me)
    if link: bpy.context.scene.collection.objects.link(o)
    return o
MOV=[]; VAL=[]; CALL=[]
def moving(o,P): V,A=field(P); MOV.append((o,P,V,A)); return o
def beat(ph):
    v,a=timing(ph); av,sl=openings(ph)
    for o,P,V,A,cl in VAL:
        o.data.vertices.foreach_set('co',((P+(1-av)*cl+v*V+a*A)*S).astype(np.float32).ravel()); o.data.update()
    for fn in CALL: fn(ph,v,a,av,sl)
    for o,P,V,A in MOV: o.data.vertices.foreach_set('co',((P+v*V+a*A)*S).astype(np.float32).ravel()); o.data.update()
def cut(o,n,p0,name,keep_mats):
    """slice object o by plane (normal n points to the removed side); cut face gets the last material"""
    from mathutils import Vector,Matrix
    n=np.asarray(n,float); n/=np.linalg.norm(n); bpy.ops.mesh.primitive_cube_add(size=1); b=bpy.context.object; b.scale=(40,40,40); b.rotation_euler=Vector(tuple(n)).to_track_quat('Z','Y').to_euler(); b.location=tuple(np.asarray(p0)*S+n*20)
    b.data.materials.append(keep_mats[-1]); m=o.modifiers.new('b','BOOLEAN'); m.operation='DIFFERENCE'; m.object=b; m.solver='EXACT'; m.material_mode='TRANSFER'
    bpy.context.view_layer.update(); dg=bpy.context.evaluated_depsgraph_get(); me=bpy.data.meshes.new_from_object(o.evaluated_get(dg)); o.modifiers.clear(); bpy.data.objects.remove(b); 
    me.calc_loop_triangles(); T=np.empty(len(me.loop_triangles)*3,np.int32); me.loop_triangles.foreach_get('vertices',T); pi=np.empty(len(me.loop_triangles),np.int32); me.loop_triangles.foreach_get('polygon_index',pi); mi=np.empty(len(me.polygons),np.int32); me.polygons.foreach_get('material_index',mi); V=np.empty(len(me.vertices)*3,np.float32); me.vertices.foreach_get('co',V); return V.reshape(-1,3)/S,T.reshape(-1,3),mi[pi]

def slicepart(V,F,planes,fill=True):
    """trim a vessel with clean flat cuts: planes = [(point,normal)], the side the normal points to is removed"""
    import bmesh
    from mathutils import Vector
    me=bpy.data.meshes.new('t'); me.from_pydata(V.tolist(),[],F.tolist()); bm=bmesh.new(); bm.from_mesh(me)
    for p,n in planes:
        g=bm.verts[:]+bm.edges[:]+bm.faces[:]; r=bmesh.ops.bisect_plane(bm,geom=g,plane_co=Vector(tuple(map(float,p))),plane_no=Vector(tuple(map(float,n))),clear_outer=True)
        if fill:
            e=[q for q in r['geom_cut'] if isinstance(q,bmesh.types.BMEdge)]
            try: bmesh.ops.holes_fill(bm,edges=e,sides=0)
            except Exception: pass
    bmesh.ops.triangulate(bm,faces=bm.faces[:]); bm.to_mesh(me); bm.free(); V=np.array([v.co[:] for v in me.vertices]); F=np.array([p.vertices[:] for p in me.polygons],np.int32); bpy.data.meshes.remove(me); return V,F
def biggest(V,F,k=1,near=None):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components as cc
    n=len(V); e=np.vstack([F[:,:2],F[:,1:]]); _,l=cc(coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),(n,n)),directed=False); u,c=np.unique(l[F[:,0]],return_counts=True); keep=u[np.argsort(-c)[:k]]; f=F[np.isin(l[F[:,0]],keep)]; q,i=np.unique(f,return_inverse=True); return V[q],i.reshape(-1,3).astype(np.int32)
def openings(ph):
    """AV valve opening, semilunar opening (0..1) through one beat"""
    if ph<.20: av=.55+.35*sm(ph/.08)*(1-sm((ph-.12)/.07)); av*=1-sm((ph-.17)/.05)
    elif ph<.62: av=0.
    else: av=sm((ph-.62)/.06)*(1-.45*sm((ph-.76)/.12))
    return float(av),float(sm((ph-.27)/.05)*(1-sm((ph-.52)/.06)))
