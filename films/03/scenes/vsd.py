# a baby's heart with a hole between the ventricles, one beat = 40 frames. MODE vsd: bright blood crosses to the right (0-159, loop 120-159); blue: the right wall gets thick, then dark blood crosses to the left (0-239, loop 200-239)
MD=os.environ.get('MODE','vsd'); BLU=MD=='blue'
wall(NC,base); keepb=lambda V:(V-base)@NC<1.5; PL=[(base+NC*1.0,NC)]
WO=[o for o in scn.objects if o.name.startswith('wall')][0]; WV=[m[1] for m in MOV if m[0]==WO][0]
pl=lambda p:p-NC*((p-base)@NC); c0=pl(LVB+lax*22.); T0=ts-NC*(ts@NC); T0/=np.linalg.norm(T0); cp=WV[np.abs((WV-base)@NC)<.4]; q=cp-c0; on=np.abs(q-np.outer(q@T0,T0)).max(1)<1.6; sv=np.sort((q@T0)[on]); sv=sv[sv>4]; print('septum along ts',sv.round(1)[::max(1,len(sv)//30)])
gaps=np.where(np.diff(sv)>5)[0]; sL=sv[0]; sR=sv[gaps[0]] if len(gaps) else sL+10; print('left face',sL,'right face',sR); HC_=c0+T0*(sL+sR)/2; W2=sR-sL
import bmesh
from mathutils import Matrix,Vector
bm=bmesh.new(); bmesh.ops.create_cone(bm,cap_ends=True,segments=40,radius1=7.6,radius2=7.6,depth=W2+7.); zq=Vector(T0).to_track_quat('Z','Y').to_matrix().to_4x4(); cu=bpy.data.meshes.new('cut'); bm.to_mesh(cu); bm.free(); CU=bpy.data.objects.new('cut',cu); scn.collection.objects.link(CU); CU.matrix_world=Matrix.Translation(Vector(HC_*S))@zq@Matrix.Scale(float(S),4); CU.hide_render=True; cu.materials.append(mus)
md=WO.modifiers.new('b','BOOLEAN'); md.object=CU; md.operation='DIFFERENCE'; md.solver='EXACT'; bpy.context.view_layer.update(); ev=WO.evaluated_get(bpy.context.evaluated_depsgraph_get()).to_mesh(); ev.calc_loop_triangles(); V=np.empty(len(ev.vertices)*3); ev.vertices.foreach_get('co',V); V=V.reshape(-1,3)/S; F=np.empty(len(ev.loop_triangles)*3,np.int32); ev.loop_triangles.foreach_get('vertices',F); F=F.reshape(-1,3); mi=np.empty(len(F),np.int32); ev.loop_triangles.foreach_get('material_index',mi); mi=np.clip(mi,0,1); print('hole mesh',len(WV),len(V))
VN=np.empty(len(ev.vertices)*3); ev.vertices.foreach_get('normal',VN); VN=VN.reshape(-1,3)
MOV[:]=[m for m in MOV if m[0]!=WO]; bpy.data.objects.remove(WO); WO=mesh('wall',V,F,[mus,cf],mi); attr(WO,'fat',fatw(V)*(np.linalg.norm(V-(la+[-6,0,3]),axis=1)>40)*.5); moving(WO,V)
mitral(); tricuspid(); [vessel([k],pap,[(base+NC*.3,NC)]) for k in PAP]; parts(COR,cor,keepb); parts(CV,corv,keepb); vessel(['FMA66643'],pve,[((0,0,44),(0,0,1)),((52,0,0),(1,0,0)),((-48,0,0),(-1,0,0)),((0,64,0),(0,1,0)),((0,0,-14),(0,0,-1))]+PL,1); cava(PL)
_m0=morph; ss=lambda f,a,b:float(sm(np.clip((f-a)/(b-a),0,1)))
def morph(P):      # hyp here means: thick wall of the RIGHT ventricle, grown outwards
    d,_=_m0(P); q=P-LVB; h=q@lax; e=q-np.outer(h,lax); s=e@ts; w=sm((h/LL+.10)/.25)*(1-.5*sm((h/LL-.8)/.3))*sm((s-(sR+14))/9.); er=e/(np.linalg.norm(e,axis=1)[:,None]+1e-6); return d,er*(7.*w)[:,None]
flow('ri',[(-34,8,30),(-32,6,16),(-27,2,2),(-14,-6,-11),(0,-14,-22),(14,-22,-32)],[8,9,9,8,8,6],dark(),lambda ph:ADV[0],nl=46,size=1.3,step=26,fade=(.07,.98)); flow('li',[(-4,33,24),(6,33,19),(17,29,8),(21,20,-10),(28,6,-22),(36,-8,-30),(44,-20,-36)],[6,9,9,8,8,7,3],brt(),lambda ph:ADV[0],nl=60,size=1.3,step=26,fade=(.05,.98))
import sicklib as SL
X_,Fc=SL.cell_grid(22,12); sh=[kit.mesh_obj(n,X_*1.3*S,Fc,m,link=False).data for n,m in (('sb',brt()),('sd',dark()))]; rg=np.random.default_rng(5); U_=np.cross(T0,NC); NB=84
SH=[[(kit.instance('sh',me),rg.normal(0,1,3),rg.uniform(0,6,3),(k+.5)/NB) for k in range(NB)] for me in (sh if BLU else sh[:1]) for _ in range(2)]
PT=spline([HC_-T0*(W2/2+21)+lax*7,HC_-T0*(W2/2+9)+lax*2.,HC_,HC_+T0*(W2/2+8)-lax*2.,HC_+T0*(W2/2+15)-lax*11,HC_+T0*(W2/2+15)-lax*24])[0]; PT2=spline([HC_+T0*(W2/2+17)+lax*9,HC_+T0*(W2/2+8)+lax*2,HC_,HC_-T0*(W2/2+8)-lax*2.,HC_-T0*(W2/2+16)-lax*10,HC_-T0*(W2/2+17)-lax*24])[0]
D1,D2=[_m0(P)[0] for P in (PT,PT2)]; DH=_m0(HC_[None])[0][0]
lights(NC); ct=np.array((.6,.1,-1.5)); kit.look(cam,tuple(ct+NC*17.5),tuple(ct),(0,.25,1)); ADV=[0.]
def frame(f):
    k=float(ss(f,40,130)) if BLU else 0.; MK.update(dil=.22*(1-k) if BLU else .10+.12*float(ss(f,0,110)),hyp=k,w=1-.2*k); ADV[0]=int(f//40)+fillp((f%40)/40); beat((f%40)/40); CU.hide_render=True
    for g,L in enumerate(SH):
        kind,par=divmod(g,2); P,DD=(PT,D1) if kind==0 else (PT2,D2)
        b=int(f//40); b0=b if b%2==par else b-1
        am=(1-float(ss(b0*40+20,40,140)) if BLU else 1.) if kind==0 else float(ss(b0*40+20,130,215))
        for o,v,rt,u in L:
            t=f-(b0*40+9+15*u); q=t/50.; ok=0<q<1 and (u*NB*.618)%1<am
            o.hide_render=not ok
            if not ok: continue
            j=min(int(q*399),398); nk=abs(np.linalg.norm(P[j]-HC_)); wd=2.3+min(2.8,.13*nk); p=P[j]+MK['dil']*DD[j]+wd*(np.clip(v[0],-1.4,1.4)*U_+np.clip(v[1],-1.4,1.4)*NC*.6)+NC*.5; o.location=tuple(p*S); o.rotation_euler=tuple(rt+6*q); e=min(1,q/.10,(1-q)/.12); o.scale=(e,)*3
