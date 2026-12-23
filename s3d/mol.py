"""Molecular scenes of the sickle pilot in the approved realistic look (Cycles). python3 mol.py SCENE frames out spp width"""
import sys, os, time, math, numpy as np; sys.path.insert(0,'/home/claude/s3d')
import bpy, kit; kit.reset()
import cyc, sicklib as S, mol3d
from kit import ramp
sc,frs,out,spp,WW=sys.argv[1],[int(q) for q in sys.argv[2].split(',')],sys.argv[3],int(sys.argv[4]),int(sys.argv[5])
FPS=24; cyc.setup((WW,WW*16//9),spp,3); cyc.world((.30,.10,.10),k=.8); scn=bpy.context.scene
def pm(name,col,rough=.42,bump=.15,ns=6,emis=0,coat=.15,sss=0.):
    m=cyc.flesh(name,col,sss=sss,scale=.12,rough=rough,bump=bump,nscale=ns,mottled=.18,coat=coat,nscale2=1.5)
    if emis: P=m.node_tree.nodes['Principled BSDF']; P.inputs['Emission Color'].default_value=(*col,1); P.inputs['Emission Strength'].default_value=emis
    return m
AL,BE=(.62,.16,.12),(.42,.025,.045)
ma,mb=pm('ma',AL),pm('mb',BE); mh=pm('mh',(.95,.42,.05),emis=.35); mo=pm('mo',(.65,.88,1),rough=.2,emis=.5); mst=pm('mst',(1,.72,.10),emis=.45); mneg=pm('mneg',(.20,.42,1),emis=.35)
def lights(k=1.0):
    cyc.area('k',(-7,-10,9),(0,0,0),5,1300*k,(1,.95,.9)); cyc.area('r',(8,5,7),(0,0,0),4,1500*k,(1,.5,.38)); cyc.area('f',(6,-10,-6),(0,0,0),8,300*k,(.75,.85,1))
def haze(col,near,far):  # depth fog through the mist pass is costly: use shader-side fade by camera distance
    for m in bpy.data.materials:
        if not m.use_nodes or 'Principled BSDF' not in m.node_tree.nodes: continue
        nt=m.node_tree; L=nt.links.new; P=nt.nodes['Principled BSDF']; O=[q for q in nt.nodes if q.type=='OUTPUT_MATERIAL'][0]; src=O.inputs[0].links[0].from_socket
        c=nt.nodes.new('ShaderNodeCameraData'); r=nt.nodes.new('ShaderNodeMapRange'); r.inputs['From Min'].default_value=near; r.inputs['From Max'].default_value=far; L(c.outputs['View Distance'],r.inputs['Value'])
        e=nt.nodes.new('ShaderNodeEmission'); e.inputs[0].default_value=(*col,1); M=nt.nodes.new('ShaderNodeMixShader'); L(r.outputs[0],M.inputs[0]); L(src,M.inputs[1]); L(e.outputs[0],M.inputs[2]); L(M.outputs[0],O.inputs[0])
        lp=nt.nodes.new('ShaderNodeLightPath'); mu=nt.nodes.new('ShaderNodeMath'); mu.operation='MULTIPLY'; L(lp.outputs['Is Camera Ray'],mu.inputs[0]); L(r.outputs[0],mu.inputs[1]); L(mu.outputs[0],M.inputs[0])
FOG=(.075,.012,.014)
def bgfog():  # camera sees the dark plasma colour, lighting stays bright
    nt=bpy.context.scene.world.node_tree; L=nt.links.new; b=nt.nodes['Background']; o=[q for q in nt.nodes if q.type=='OUTPUT_WORLD'][0]; b2=nt.nodes.new('ShaderNodeBackground'); b2.inputs[0].default_value=(*FOG,1); lp=nt.nodes.new('ShaderNodeLightPath'); M=nt.nodes.new('ShaderNodeMixShader'); L(lp.outputs['Is Camera Ray'],M.inputs[0]); L(b.outputs[0],M.inputs[1]); L(b2.outputs[0],M.inputs[2]); L(M.outputs[0],o.inputs[0])
bgfog()
def patch(me,pts,rad,mats):  # recolour the surface around given atoms; extra material slots
    from scipy.spatial import cKDTree
    n=len(me.polygons); c=np.empty(n*3); me.polygons.foreach_get('center',c); d,_=cKDTree(pts).query(c.reshape(-1,3)); mi=np.empty(n,np.int32); me.polygons.foreach_get('material_index',mi); k=len(me.materials)
    for m in mats: me.materials.append(m)
    mi[d<rad]=k; me.polygons.foreach_set('material_index',mi); me.update(); return k
def look(cam,loc,tgt,up=(0,0,1),fs=None):
    kit.look(cam,loc,tgt,up)
    if fs: cam.data.dof.use_dof=True; cam.data.dof.focus_distance=float(np.linalg.norm(np.array(loc)-np.array(tgt))); cam.data.dof.aperture_fstop=fs
rng=np.random.default_rng(2); K=.05
def oxy():
    O=S.oxyhb(); C=np.mean([a['p'] for at,k in O if k<2 for a in at],0); surf,lig=[],[]; Vl,Fl,o=[],[],0
    for at,k in O:
        if k<2:
            V,F=mol3d.surface_iso(at,.8,1.35,.5); surf.append(kit.mesh_obj(f's{len(surf)}',(V-C)*K,F[:,::-1],(ma,mb)[k])); v,f=mol3d.surface_iso(at,2.2,2.4,.5); Vl.append((v-C)*K); Fl.append(f[:,::-1]+o); o+=len(v)
        else:
            P=(np.array([a['p'] for a in at])-C)*K; r=(.8 if k==2 else 1.25)*K
            lig.append((kit.instance(f'l{len(lig)}',kit.merge_data('l',[kit._sphere_vf(p,r,14,9) for p in P]+([kit._cyl_vf(P[i],P[j],.4*K) for i,j in mol3d.bonds(at)] if k==2 else []),mh if k==2 else mo)),k,P.mean(0)))
    low=kit.mesh_obj('low',np.vstack(Vl),np.vstack(Fl),pm('mlow',(.50,.05,.045)),link=False).data
    return surf,lig,low
def hbs(i,sp=.8,sg=1.35,tag=''):
    me=S.tet_data(i,K,sp,sg,tag); me.materials[0]=ma; me.materials[1]=mb; return me
def rin(f,a,b): return ramp(f/FPS,a,b)
exec(open(f'/home/claude/s3d/pilot/{sc}.py').read())
for f in frs:
    p=out%f
    if os.path.exists(p): continue
    frame(f); t=time.time(); cyc.render(p+'.tmp.jpg'); os.rename(p+'.tmp.jpg',p); print('TIME',f,round(time.time()-t,1),flush=True)
