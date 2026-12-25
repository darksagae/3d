"""Copy of s3d/heartfilm.py for film 5: adds morph (stretched, thick) and weak beats. SHOT is read from films/05/scenes.
python3 films/05/heart.py SHOT frames out spp size   (square RGBA renders, beat = 20 frames)"""
import sys; sys.path.insert(0,'/home/claude/s3d')
shot,frs,out,spp,WW=sys.argv[1],[int(q) for q in sys.argv[2].split(',')],sys.argv[3],int(sys.argv[4]),int(sys.argv[5])
from hlib import *
from scipy.spatial import cKDTree
HH=int(sys.argv[6]) if len(sys.argv)>6 else WW; cyc.setup((WW,HH),spp,4); cyc.world((.34,.17,.17),k=.75); scn=bpy.context.scene; scn.render.film_transparent=True; scn.render.image_settings.file_format='PNG'; scn.render.image_settings.color_mode='RGBA'; scn.cycles.transparent_max_bounces=14
G=lambda k:(D['p_'+k+'_v'].astype(float),D['p_'+k+'_f'])
ART={'FMA3736':'aorta1','FMA3768':'arch','FMA3784':'desc'}; COR=['FMA3802','FMA3818','FMA3895']; CV=['FMA4706','FMA4707','FMA4713','FMA71567','FMA76751']; PAP=['FMA7260','FMA7261','FMA7262','FMA7266']
def mat(name,col,**k): d=dict(sss=0,rough=.36,bump=.3,nscale=1.4,mottled=.3,coat=.35,nscale2=.45); d.update(k); return cyc.flesh(name,col,**d)
def fatmix(m,attr='fat',col=(.80,.55,.22)):  # yellow fat along the coronary grooves
    nt=m.node_tree; L=nt.links.new; P=nt.nodes['Principled BSDF']; src=P.inputs['Base Color'].links[0].from_socket; a=nt.nodes.new('ShaderNodeAttribute'); a.attribute_name=attr; mx=nt.nodes.new('ShaderNodeMix'); mx.data_type='RGBA'; L(a.outputs['Fac'],mx.inputs[0]); L(src,mx.inputs[6]); mx.inputs[7].default_value=(*col,1); L(mx.outputs[2],P.inputs['Base Color'])
def attr(o,name,v): a=o.data.attributes.new(name,'FLOAT','POINT'); a.data.foreach_set('value',np.asarray(v,np.float32))
def noise(P,fr,seed,n=8): r=np.random.default_rng(seed); return sum(np.sin(P@r.normal(0,fr,3)+r.uniform(0,6)) for _ in range(n))/n**.5
mus=mat('mus',(.50,.075,.06)); fatmix(mus); cf=mat('cf',(.56,.13,.10),rough=.46,nscale=3.2,bump=.35,coat=.2,nscale2=1.); val=mat('val',(.88,.74,.60),rough=.33,nscale=2.,bump=.15,mottled=.12); pap=mat('pap',(.60,.16,.12),nscale=2.5); art=mat('art',(.72,.07,.05),bump=.12,nscale=.9); pa=mat('pa',(.18,.24,.55),bump=.12,nscale=.9); ven=mat('ven',(.14,.20,.50),bump=.12,nscale=.9); cor=mat('cor',(.78,.05,.035),bump=.08); corv=mat('corv',(.12,.16,.42),bump=.08); pve=mat('pve',(.62,.13,.12),bump=.12,nscale=.9)
corP=np.vstack([G(k)[0] for k in COR+CV]); KC=cKDTree(corP)
def fatw(P,N=None):
    d,i=KC.query(P); out=1. if N is None else (np.einsum('ij,ij->i',corP[i]-P,N)>-1.2)
    cl=np.minimum.reduce([np.linalg.norm(P-c,axis=1)/r for c,r in ((la,34),(ra,27),(mv,20),(tv,20))]); out=out*(cl>1)
    return out* np.clip(1-(d-1.5)/(3.6+2.2*noise(P,.16,3)),0,1)*np.clip(.75+.35*noise(P,.35,5),0,1)
n0=np.array([0,-1.,0]); n0-=AX*(n0@AX); n0/=np.linalg.norm(n0); n1=np.cross(AX,mv-tv); n1/=np.linalg.norm(n1); n1*=np.sign(n1@n0)
NC=n0*.2+n1*.8; NC/=np.linalg.norm(NC)
def orient(P,F):
    v=P[F]; return F if np.einsum('ij,ij->',v[:,0]-P.mean(0),np.cross(v[:,1]-P.mean(0),v[:,2]-P.mean(0)))>0 else F[:,::-1]
def refine(V,T,mi,mx=2.2):
    import bmesh
    me=bpy.data.meshes.new('r'); me.from_pydata(V.tolist(),[],T.tolist()); me.polygons.foreach_set('material_index',mi.astype(np.int32)); bm=bmesh.new(); bm.from_mesh(me)
    for _ in range(9):
        E=[e for e in bm.edges if e.calc_length()>mx and any(f.material_index==1 for f in e.link_faces)]
        if not E: break
        bmesh.ops.subdivide_edges(bm,edges=E,cuts=1,use_grid_fill=False); bmesh.ops.triangulate(bm,faces=[f for f in bm.faces if len(f.verts)>3],quad_method='SHORT_EDGE',ngon_method='BEAUTY')
        bmesh.ops.beautify_fill(bm,faces=[f for f in bm.faces if f.material_index==1],edges=[e for e in bm.edges if len(e.link_faces)==2 and all(f.material_index==1 for f in e.link_faces)])
    bm.verts.ensure_lookup_table(); bm.verts.index_update(); V=np.array([v.co[:] for v in bm.verts]); T=np.array([[v.index for v in f.verts] for f in bm.faces],np.int32); m=np.array([f.material_index for f in bm.faces],np.int32); bm.free(); print('refined',len(V),np.bincount(m)); return V,T,m
def wall(cutn=None,p0=None,mm=None):
    V,F=D['wall_v'].astype(float),D['wall_f']; mm=mm or mus
    if cutn is None: o=mesh('wall',V,F,[mm])
    else:
        fn='/home/claude/real/hf/cut_%s.npz'%('_'.join('%.2f'%q for q in np.r_[cutn,p0]))
        if not os.path.exists(fn): t=mesh('t',V,F,mm); a,b,c=cut(t,cutn,p0,'c',[mm,cf]); bpy.data.objects.remove(t); a,b,c=refine(a,b,c); np.savez(fn,V=a,T=b,mi=c)
        q=np.load(fn); V=q['V'].astype(float); o=mesh('wall',V,q['T'],[mm,cf],q['mi'])
        sh=o.data; # crisp edge between cut face and wall
        mi=q['mi']; 
        import bmesh
        bm=bmesh.new(); bm.from_mesh(sh)
        for e in bm.edges:
            if len(e.link_faces)==2 and e.link_faces[0].material_index!=e.link_faces[1].material_index: e.smooth=False
        bm.to_mesh(sh); bm.free()
    n_=np.empty(len(V)*3,np.float32); o.data.vertices.foreach_get('normal',n_); attr(o,'fat',(0. if cutn is not None and 0 else 1.)*fatw(V,n_.reshape(-1,3)) if len(o.data.vertices)==len(V) else fatw(V)); return moving(o,V)
def parts(ks,m,clip=None):
    r=[]
    for k in ks:
        V,F=G(k)
        if clip is not None:
            keep=clip(V); F=F[keep[F].all(1)]
            if len(F)<20: continue
        r.append(moving(mesh(k,V,orient(V,F),m),V))
    return r
def lad():
    W=D['wall_v'].astype(float); fr=W[W[:,1]<6]; T2=cKDTree(fr[:,[0,2]]); r=[]
    def path(q,r0,r1,nm):
        P,_=spline([(x,0,z) for x,z in q],90); y=np.array([fr[T2.query_ball_point(p[[0,2]],2.6),1].min() if len(T2.query_ball_point(p[[0,2]],2.6)) else np.nan for p in P]); ok=~np.isnan(y); y=np.interp(np.arange(len(y)),np.where(ok)[0],y[ok]); y=np.convolve(np.r_[[y[0]]*6,y,[y[-1]]*6],np.ones(13)/13,'valid'); P[:,1]=y-.7+.25*np.sin(np.arange(90)*.5)+(6*np.clip(1-np.arange(90)/9,0,1)+3*np.clip((np.arange(90)-83)/6,0,1) if nm=='lad0' else 0)
        n_=12; Tn=np.gradient(P,axis=0); Tn/=np.linalg.norm(Tn,axis=1)[:,None]; A=np.cross(Tn,[0,1,0]); A/=np.linalg.norm(A,axis=1)[:,None]; B_=np.cross(Tn,A); rr=np.linspace(r0,r1,90); th=np.arange(n_)/n_*2*np.pi
        V=(P[:,None]+rr[:,None,None]*(np.cos(th)[None,:,None]*A[:,None]+np.sin(th)[None,:,None]*B_[:,None])).reshape(-1,3); F=[]
        for i in range(89):
            for j in range(n_): k=(j+1)%n_; F+=[(i*n_+j,i*n_+k,(i+1)*n_+k),(i*n_+j,(i+1)*n_+k,(i+1)*n_+j)]
        r.append(moving(mesh(nm,V,orient(V,np.array(F)),lm),V))
    lm=mat('lad',(.78,.05,.035),bump=.08)
    path([(24,34),(30,24),(34.5,13),(35,0),(35.5,-15),(37.5,-30),(39.5,-40),(42,-47)],1.5,.5,'lad0'); path([(34.5,9),(41,2),(47,-7),(51,-18),(54,-27)],1.05,.35,'lad1'); path([(35.3,-10),(42,-17),(47,-26),(50,-36)],.95,.3,'lad2'); path([(34.5,6),(28,2),(23,-5),(20,-13)],.8,.28,'lad3'); return r
def lights(d,k=1.,up=(0,0,1)):
    d=np.asarray(d,float); d/=np.linalg.norm(d); u=np.asarray(up,float); r=np.cross(d,u); r/=np.linalg.norm(r); u=np.cross(r,d); c=np.zeros(3)
    cyc.area('k',tuple(d*17-r*(-10)+u*13),tuple(c),6,6200*k,(1,.95,.9)); cyc.area('f',tuple(d*18+r*-14-u*7),tuple(c),10,1700*k,(1,.88,.84)); cyc.area('r',tuple(-d*10-r*12+u*14),tuple(c),6,5200*k,(1,.62,.5)); cyc.area('r2',tuple(-d*9+r*14+u*2),tuple(c),6,3200*k,(.6,.72,1))
cam=kit.camera(50); cam.data.sensor_fit='HORIZONTAL'; cam.data.sensor_width=36
def vessel(ks,m,planes,k=1,fill=True):
    V,F=[],[]; o=0
    for q in ks: a,b=G(q); V.append(a); F.append(orient(a,b)+o); o+=len(a)
    V,F=slicepart(np.vstack(V),np.vstack(F),planes,fill)
    if len(F)<20: return None
    V,F=biggest(V,F,k); return moving(mesh(ks[0],V,F,m),V)
def pulm_art(extra=()): return vessel(['FMA66326'],pa,[((0,0,62),(0,0,1)),((50,0,0),(1,0,0)),((-30,0,0),(-1,0,0)),((0,52,0),(0,1,0)),((0,0,12),(0,0,-1))]+list(extra))
def pulm_vein(extra=()): return vessel(['FMA66643'],pve,[((0,0,44),(0,0,1)),((52,0,0),(1,0,0)),((-48,0,0),(-1,0,0)),((0,64,0),(0,1,0)),((0,0,-14),(0,0,-1))]+list(extra),4)
def aorta(extra=()): return vessel(['FMA3736'],art,list(extra)),vessel(['FMA3768'],art,[((0,0,97),(0,0,1))]+list(extra)),vessel(['FMA3784'],art,[((0,0,40),(0,0,-1))]+list(extra))
def cava(extra=()): return vessel(['FMA4720'],ven,list(extra)),vessel(['FMA10951'],ven,[((0,0,-46),(0,0,-1))]+list(extra))
def avvalve(k,c,tip,bot,m=None):
    """real leaflets with chordae: rest = open; closing brings the free edges together at the centre while chordae stay tied to the papillary muscles"""
    V,F=G(k); d=(V-c)@AX; q=V-c-np.outer(d,AX); top=np.percentile(d,3); d=d-top; b=sm(d/tip)*(1-sm((d-tip)/(bot-tip))); cl=-q*(.86*b)[:,None]-AX*(np.minimum(d,tip)*.45*b)[:,None]
    o=mesh(k,V,orient(V,F),m or val); a,z=field(V); VAL.append((o,V,a,z,cl)); return o
def mitral(): return avvalve('FMA7235',mv,11,26)
def tricuspid(): return avvalve('FMA7234',tv,11,26)
def semilunar(c,n,R,name,m=None):
    """three pocket cusps generated on the real valve ring (centre c, outflow direction n, radius R)"""
    n=np.asarray(n,float); n/=np.linalg.norm(n); a=np.cross(n,[0,1,.2]); a/=np.linalg.norm(a); b=np.cross(n,a); NT,NS=90,12; t=np.arange(NT)/NT*2*np.pi; loc=(t/(2*np.pi)*3)%1; g=np.sin(np.pi*loc); lf=(t/(2*np.pi)*3).astype(int); u=np.linspace(0,1,NS)
    F=[]
    for i in range(NT):
        for j in range(NS-1):
            if lf[i]!=lf[(i+1)%NT] and j>0: continue
            k=(i+1)%NT; F+= [(i*NS+j,k*NS+j,k*NS+j+1),(i*NS+j,k*NS+j+1,i*NS+j+1)]
    ring=np.cos(t)[:,None]*a+np.sin(t)[:,None]*b; hinge=-(.55*R)*g  # scalloped hinge line, commissures highest
    def shape(op):
        rr=R*(1-(1-op*.86)*np.outer(g**.35*0+1,u**1.15)*.985); z=np.outer(hinge,1-u)+np.outer(np.ones(NT),(.10+.55*op*0+.38*op)*R*u)-(1-op)*.30*R*np.outer(g,np.sin(np.pi*u))
        return (c+rr[...,None]*ring[:,None]+z[...,None]*n).reshape(-1,3)
    P0=shape(0); o=mesh(name,P0,F,m or val); md=o.modifiers.new('t','SOLIDIFY'); md.thickness=.07; md.offset=0; md=o.modifiers.new('s','SUBSURF'); md.levels=md.render_levels=1; Vv,Aa=field(np.repeat(c[None],len(P0),0))
    CALL.append(lambda ph,v,a_,av,sl: (o.data.vertices.foreach_set('co',((shape(sl)+v*Vv+a_*Aa)*S).astype(np.float32).ravel()),o.data.update())); return o
def spline(p,n=400):
    from scipy.interpolate import splprep,splev
    p=np.asarray(p,float); tck,_=splprep(p.T,s=0,k=3); q=np.array(splev(np.linspace(0,1,4000),tck)).T; L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]; x=np.linspace(0,L[-1],n); return np.stack([np.interp(x,L,q[:,i]) for i in range(3)],1),L[-1]
def flow(name,pts,rad,mat_,adv,nl=26,size=1.15,fade=(.02,.98),seed=1,step=None):
    """blood cells moving along a path; one beat moves every cell exactly one spacing, so the beat loops. adv(ph)->0..1 progress in the beat"""
    P,L=spline(pts); rad=np.interp(np.linspace(0,1,len(P)),np.linspace(0,1,len(rad)),rad); T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; Nn=np.cross(T,[.3,.2,1.]); Nn/=np.linalg.norm(Nn,axis=1)[:,None]; B=np.cross(T,Nn)
    import sicklib as SL
    X,Fc=SL.cell_grid(22,12); me=kit.mesh_obj(name,X*size*S,Fc,mat_,link=False).data; r=np.random.default_rng(seed); step=step or 34.; m=int(L/step); obs=[]
    for l in range(nl):
        a,q,ph0,rt=r.uniform(0,6.28),r.uniform(0,1)**.5*.86,r.uniform(0,1),r.uniform(0,6,3)
        for i in range(m+1): obs.append((kit.instance(name,me),l,i,a,q,ph0,rt+i*0))
    fV,fA=field(P); _mo=morph(P); fM=lambda j:sum(MK[k_]*q_[j] for k_,q_ in _mo.items() if MK[k_]); RADS[name]=(rad,rad.copy())
    def go(ph,v,a_,av,sl):
        k=adv(ph)
        for o,l,i,a,q,p0,rt in obs:
            u=((i+p0+k)%(m+1))*step/L
            if not(fade[0]<u<min(fade[1],MK['fe'])) or (l*.618)%1>MK.get('n',1): o.hide_render=True; continue
            j=min(int(u*(len(P)-1)),len(P)-1); o.hide_render=False; R_=rad[j]*q*(1-.30*v*(1 if abs(fV[j]).sum()>3 else 0)); c=P[j]+fM(j)+v*fV[j]*MK['w']+a_*fA[j]+R_*(1+.28*MK['dil']-.12*MK['hyp'])*(math.cos(a+2*u)*Nn[j]+math.sin(a+2*u)*B[j]); o.location=tuple(c*S); o.rotation_euler=tuple(rt+3*(i+p0+k)*0+np.array([2.1,1.3,.7])*2*math.pi*0+4*u); e=min(1,(u-fade[0])/.04,(min(fade[1],MK['fe'])-u)/.04); o.scale=(e,)*3
    CALL.append(go); return P
# pulsatile progress: filling flow (diastole) and ejection flow (systole)
fillp=lambda ph:float((.72*sm((ph-.62)/.22)+.28*(sm(ph/.16)))if ph>=.62 else .72*0+ .28*sm(ph/.16)) if False else float(.28*sm(ph/.16)+.72*sm((ph-.62)/.30))
ejp=lambda ph:float(sm((ph-.27)/.27))
AO=lambda:None
_a=G('FMA3736')[0]; aoV=_a[_a[:,2]<_a[:,2].min()+5].mean(0)
RIN=[(-33,8,82),(-34,6,58),(-33,3,30),(-30,1,8),(-15,-6,-9),(4,-20,-26),(22,-34,-35)]; ROUT=[(22,-34,-35),(14,-36,-18),(8,-31,4),(9,-22,26),(11,-12,44),(18,4,54),(30,16,58)]
LIN=[(48,42,18),(34,40,16),(20,33,8),(21,20,-12),(31,4,-23),(42,-16,-33)]; LOUT=[(42,-16,-33),(30,-10,-20),(12,2,-3),tuple(aoV),tuple(aoV+[-7,-6,18]),(-14,-2,50),(-6,12,78),(0,36,88)]
dark=lambda:mat('dk',(.13,.05,.26),rough=.3,bump=.05,emis=0) if False else cyc.flesh('dk',(.16,.06,.34),sss=0,rough=.3,bump=.05,nscale=3,mottled=.15,coat=.4)
brt=lambda:cyc.flesh('br',(.72,.02,.015),sss=0,rough=.3,bump=.05,nscale=3,mottled=.15,coat=.4)
def cap(lim,ax=2): return lambda V:V[:,ax]<lim
great=lambda V:(V[:,2]<72)&(V[:,1]<62)
HERE=os.path.dirname(os.path.abspath(__file__)); exec(open(HERE+'/morph.py').read()); exec(open(f'{HERE}/scenes/{shot}.py').read())
if os.environ.get('ANCH') and shot=='cor': lad()
if os.environ.get('LAD'):
    k1=len(MOV); L_=lad(); 
    if shot=='open': LIFT+=L_
    hm=bpy.data.materials.new('hold'); hm.use_nodes=True; nt=hm.node_tree; nt.nodes.clear(); a_=nt.nodes.new('ShaderNodeHoldout'); b_=nt.nodes.new('ShaderNodeOutputMaterial'); nt.links.new(a_.outputs[0],b_.inputs[0])
    for o in scn.objects:
        if o.type=='MESH' and not o.name.startswith('lad'):
            if shot in('glass','glass4','cond'): o.hide_render=True
            else:
                for i in range(len(o.data.materials)): o.data.materials[i]=hm
    if shot in('glass','glass4','cond'):
        MOV[:]=MOV[k1:]; VAL[:]=[]; CALL[:]=[]
if 'frame' not in globals():
    def frame(f): beat((f%40)/40)

if os.environ.get('ANCH'):
    # follow real 3D parts: choose a mesh vertex per label that the camera truly sees, then record its screen position in every frame
    import json
    from bpy_extras.object_utils import world_to_camera_view as wcv
    from mathutils import Vector
    spec=json.loads(os.environ['ANCH']); dg0=None; asp=WW/HH; recs={}
    def verts(o): a=np.empty(len(o.data.vertices)*3,np.float32); o.data.vertices.foreach_get('co',a); a=a.reshape(-1,3); M=np.array(o.matrix_world); return a@M[:3,:3].T+M[:3,3]
    def proj(P):
        M=np.array(cam.matrix_world.inverted()); q=P@M[:3,:3].T+M[:3,3]; k=cam.data.lens/36.; return np.stack([.5+k*q[:,0]/-q[:,2],.5-k*q[:,1]/-q[:,2]],1)
    for sp in spec:
        nm,obs,pref,fr,flt,tol,see=[sp[k] for k in ('name','obj','pref','frames','filter','tol','see')]; frame(fr[0]); bpy.context.view_layer.update()
        O=[o for o in scn.objects if o.type=='MESH' and any(o.name==q or (q.endswith('*') and o.name.startswith(q[:-1])) for q in obs)]; C=[]
        for o in O:
            n=len(o.data.vertices); ok=np.ones(n,bool); R0=next((m[1] for m in list(MOV)+list(VAL) if m[0]==o),None)
            if flt=='cap':
                mi=np.empty(len(o.data.polygons),np.int32); o.data.polygons.foreach_get('material_index',mi); lv=np.empty(len(mi)*3,np.int32); o.data.polygons.foreach_get('vertices',lv); ok=np.zeros(n,bool); ok[np.unique(lv.reshape(-1,3)[mi==1])]=True; b=np.unique(lv.reshape(-1,3)[mi==0]); ok[b]=False
            if flt in('leaf','chord'):
                c_=mv if o.name.startswith('FMA7235') else tv; d=(R0-c_)@AX; d=d-np.percentile(d,3); ok=(d>2)&(d<8) if flt=='leaf' else (d>13)&(d<23)
            if flt=='endo':
                mi=np.empty(len(o.data.polygons),np.int32); o.data.polygons.foreach_get('material_index',mi); lv=np.empty(len(mi)*3,np.int32); o.data.polygons.foreach_get('vertices',lv); ok=np.zeros(n,bool); ok[np.unique(lv.reshape(-1,3)[mi==0])]=True
            uv=proj(verts(o)); d=np.hypot(uv[:,0]-pref[0],uv[:,1]-pref[1]); j=np.where(ok)[0]; j=j[np.argsort(d[j])][:4000]; j=j[::max(1,len(j)//220)]; C+=[(o,int(q),float(d[q])) for q in j]
        hit=np.zeros((len(C),len(fr))); UV=np.zeros((len(C),len(fr),2)); by={}
        for ci,(o,q,_) in enumerate(C): by.setdefault(o.name,[]).append((ci,q))
        for fi,f in enumerate(fr):
            frame(f); bpy.context.view_layer.update(); dg=bpy.context.evaluated_depsgraph_get(); eye=np.array(cam.matrix_world.translation)
            for on,L_ in by.items():
                V=verts(bpy.data.objects[on]); idx=[q for _,q in L_]; P=V[idx]; uv=proj(P)
                for (ci,q),p,w in zip(L_,P,uv):
                    UV[ci,fi]=w
                    if not see: hit[ci,fi]=1; continue
                    M_=np.array(cam.matrix_world); Lq=np.linalg.norm(p-eye); w_=Lq*36./cam.data.lens*sp.get('rad',.009); ob=bpy.data.objects[on]; good=0
                    for a_,b_ in ((0,0),(1,0),(-1,0),(0,1),(0,-1)):
                        d=p+(M_[:3,0]*a_+M_[:3,1]*b_)*w_-eye; L=np.linalg.norm(d); r=scn.ray_cast(dg,Vector(eye),Vector(d/L)); g_=bool(r[0]) and r[4].name==on
                        if g_ and flt in('cap','endo'): g_=(ob.data.polygons[r[3]].material_index==(1 if flt=='cap' else 0))
                        if g_ and (a_,b_)==(0,0): g_=np.linalg.norm(np.array(r[1])-p)<tol*2
                        good+=g_
                    hit[ci,fi]=good/5
        sc_=hit.mean(1)-.5*np.array([c[2] for c in C]); b=int(np.argmax(sc_)); recs[sp['key']]=dict(frames=fr,uv=UV[b].round(4).tolist(),hit=hit[b].tolist(),obj=C[b][0].name); print('ANCHOR',sp['key'],C[b][0].name,'visible %.0f%%'%(100*hit[b].mean()),'worst %.0f%%'%(100*hit[b].min()),UV[b,0].round(3),'moves',np.ptp(UV[b],axis=0).round(3),flush=True)
    json.dump(recs,open(out,'w')); sys.exit()
for f in frs:
    p=out%f
    if os.path.exists(p): continue
    frame(f); t=time.time(); cyc.render(p+'.tmp.png'); os.rename(p+'.tmp.png',p); print('TIME',f,round(time.time()-t,1),flush=True)
