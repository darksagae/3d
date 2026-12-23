import sys, time, math, numpy as np; sys.path.insert(0,'/home/claude/s3d')
import bpy, kit; kit.reset()
import cyc
tag,frs,out,spp,mode=sys.argv[1],[int(q) for q in sys.argv[2].split(',')],sys.argv[3],int(sys.argv[4]),sys.argv[5]; fr=frs[0]
d=np.load(f'/home/claude/real/sim/{tag}.npz'); A=d['A'][fr].astype(float); F=d['F']
WW=int(sys.argv[6]) if len(sys.argv)>6 else 540; cyc.setup((WW,WW*16//9), spp, 4); cyc.world((.22,.07,.07), k=.7)
W,NR=2.6,1.02
sm=lambda u:(lambda u:u*u*(3-2*u))(np.clip(u,0,1))
R=lambda x:NR+(W-NR)*(1-sm((x+3.2)/2.6)+sm((x-5.2)/2.6))
def tube(off,a0,a1,nx=260,na=120,wob=0.,seed=0):
    x=np.linspace(-11,12,nx); a=np.linspace(a0,a1,na); X,Y=np.meshgrid(x,a,indexing='ij'); r=R(X)+off
    if wob: r=r+wob*(np.sin(X*1.7+3*Y+seed)*np.sin(Y*2+seed)+.5*np.sin(X*4.1-2*Y))
    V=np.stack([X,r*np.cos(Y),r*np.sin(Y)],-1).reshape(-1,3); i=np.arange((nx-1)*na).reshape(nx-1,na)[:,:-1].ravel(); return V,np.column_stack([i,i+1,i+na+1,i+na])
# vessel cut open toward camera (-y)
a0,a1=-math.pi*.70,math.pi*.60
endo=cyc.flesh('endo',(.70,.27,.23),sss=.5,scale=.5,rough=.40,bump=.35,nscale=3,mottled=.3,coat=.1,nscale2=.8)
tis=cyc.flesh('tis',(.62,.24,.20),sss=.6,scale=.8,rough=.55,bump=.9,nscale=1.6,mottled=.45,coat=.05,nscale2=.5)
V,f=tube(.02,a0,a1); kit.mesh_obj('in',V,f,endo)
Vo,_=tube(.34,a0,a1,wob=.04); n=len(V); kit.mesh_obj('out',Vo,f[:,::-1],endo)
for k in (0,119):
    e=np.arange(260)*120+k; VV=np.vstack([V[e],Vo[e]]); q=np.arange(259); kit.mesh_obj(f'rim{k}',VV,np.column_stack([q,q+1,q+261,q+260]),endo)
# endothelial nuclei
rng=np.random.default_rng(4); sv,sf=kit.icosphere_pts(3)
for i in range(16):
    x=rng.uniform(-10,11); a=rng.uniform(a0+.3,a1-.3); r=R(x)+.05; c=np.array([x,r*math.cos(a),r*math.sin(a)]); rad=np.array([0,math.cos(a),math.sin(a)]); t=np.array([1,0,0]); b=np.cross(rad,t)
    kit.mesh_obj(f'n{i}',c+sv[:,:1]*.75*t+sv[:,1:2]*.34*b+sv[:,2:3]*.13*rad,np.array(sf),endo)
# surrounding tissue: bed of cells/fibres behind
gx,gz=np.meshgrid(np.linspace(-26,26,260),np.linspace(-26,26,260),indexing='ij')
h=np.zeros_like(gx); 
for i in range(110):
    p=rng.uniform(-24,24,2); s=rng.uniform(1.6,3.2,2); th=rng.uniform(0,3); dx=(gx-p[0])*math.cos(th)+(gz-p[1])*math.sin(th); dz=-(gx-p[0])*math.sin(th)+(gz-p[1])*math.cos(th); h=np.maximum(h,1.5*np.sqrt(np.clip(1-(dx/s[0]/1.5)**2-(dz/s[1])**2,0,1)))
G=np.stack([gx,5.3-h,gz],-1).reshape(-1,3); q=np.arange(259*260).reshape(259,260)[:,:-1].ravel(); kit.mesh_obj('bed',G,np.column_stack([q,q+260,q+261,q+1]),tis)
rb=cyc.flesh('rbc',(.40,.010,.012) if tag=='normal' else (.31,.009,.017),sss=.45,scale=.3,rough=.52,bump=(.30 if tag=='normal' else .55),nscale=(16 if tag=='normal' else 11),mottled=.35,coat=.0,nscale2=2.2)
if mode=='bg': A=A[:0]
for i in range(len(A)):
    o=kit.mesh_obj(f'c{i}',A[i],F,rb); m=o.modifiers.new('s','SUBSURF'); m.levels=m.render_levels=2
cam=kit.camera(42); kit.look(cam,*(((2.6,-12.3,3.2),(.9,0,0),(-.55,0,1)) if tag=='normal' else ((-3.0,-12.2,3.6),(-1.2,0,0),(.6,0,1)))); cam.data.dof.use_dof=True; cam.data.dof.focus_distance=12.2; cam.data.dof.aperture_fstop=.45
cyc.area('k',(-6,-10,8),(-1,0,0),4,1250,(1,.95,.92)); cyc.area('r',(7,-2,8),(0,0,0),3,800,(1,.7,.6)); cyc.area('f',(2,-11,-5),(0,0,0),7,420,(.9,.92,1))

sc=bpy.context.scene
from scipy.sparse import coo_matrix,diags
_n=d['A'].shape[2]; _e=np.vstack([F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]]); _W=coo_matrix((np.ones(len(_e)*2),(np.r_[_e[:,0],_e[:,1]],np.r_[_e[:,1],_e[:,0]])),(_n,_n)).tocsr(); _W.data[:]=1; _W=diags(1/np.asarray(_W.sum(1)).ravel())@_W
def fair(X,n=9):  # Taubin smoothing: removes numerical wrinkles, keeps volume
    for _ in range(n): X=X+.5*(_W@X-X); X=X-.52*(_W@X-X)
    return X
if mode=='fg':
    if 'fast' in sys.argv:
        endo.node_tree.nodes['Principled BSDF'].inputs['Subsurface Weight'].default_value=.0
    sc.render.film_transparent=True; sc.render.image_settings.file_format='PNG'; sc.render.image_settings.color_mode='RGBA'; cam.data.dof.use_dof=False
    def hold(o):
        m=o.active_material.copy(); o.data.materials[0]=m; nt=m.node_tree; P=nt.nodes['Principled BSDF']; O=[q for q in nt.nodes if q.type=='OUTPUT_MATERIAL'][0]
        lp=nt.nodes.new('ShaderNodeLightPath'); H=nt.nodes.new('ShaderNodeHoldout'); M=nt.nodes.new('ShaderNodeMixShader'); nt.links.new(lp.outputs['Is Camera Ray'],M.inputs[0]); nt.links.new(P.outputs[0],M.inputs[1]); nt.links.new(H.outputs[0],M.inputs[2]); nt.links.new(M.outputs[0],O.inputs[0])
    for n in ('out','rim0','rim119','bed'): hold(bpy.data.objects[n])
import os
for fr in frs:
    p=out%fr if '%' in out else out
    if os.path.exists(p): continue
    if mode!='bg':
        AA=d['A'][fr].astype(float)
        for i in range(len(AA)): me=bpy.data.objects[f'c{i}'].data; me.vertices.foreach_set('co',fair(AA[i]).ravel()); me.update()
    t=time.time(); cyc.render(p+'.tmp'+p[-4:]); os.rename(p+'.tmp'+p[-4:],p); print('TIME',fr,time.time()-t,flush=True)
