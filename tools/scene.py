"""Any film. python3 tools/scene.py FILM SCENE frames out spp width [height]   (RGBA png, dark plasma/tissue background included unless noted)"""
import sys,os,time,math,numpy as np; sys.path.insert(0,'/home/claude/s3d'); ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); HERE=ROOT+'/films/'+sys.argv.pop(1)
import bpy, kit; kit.reset()
import cyc, sicklib as SL
SC,FR,OUT,SPP,WW=sys.argv[1],[int(q) for q in sys.argv[2].split(',')],sys.argv[3],int(sys.argv[4]),int(sys.argv[5]); HH=int(sys.argv[6]) if len(sys.argv)>6 else WW*16//9
scn=bpy.context.scene; cyc.setup((WW,HH),SPP,4); sm=lambda u:(lambda u:u*u*(3-2*u))(np.clip(u,0,1)); PNG=OUT.endswith('.png')
def world(col=(.30,.11,.10),k=.8,bg=(.030,.010,.013)):
    cyc.world(col,k=k); nt=scn.world.node_tree; L=nt.links.new; b=nt.nodes['Background']; o=[q for q in nt.nodes if q.type=='OUTPUT_WORLD'][0]; b2=nt.nodes.new('ShaderNodeBackground'); b2.inputs[0].default_value=(*bg,1); lp=nt.nodes.new('ShaderNodeLightPath'); M=nt.nodes.new('ShaderNodeMixShader'); L(lp.outputs['Is Camera Ray'],M.inputs[0]); L(b.outputs[0],M.inputs[1]); L(b2.outputs[0],M.inputs[2]); L(M.outputs[0],o.inputs[0])
def vmat(name,rough=.42,bump=.3,ns=6.,coat=.2,mott=.18,ns2=1.6):
    """material whose colour comes from the vertex attribute 'c', with fine mottling and relief"""
    m=cyc.flesh(name,(1,1,1),sss=0,rough=rough,bump=bump,nscale=ns,mottled=mott,coat=coat,nscale2=ns2); nt=m.node_tree; L=nt.links.new; P=nt.nodes['Principled BSDF']; s=P.inputs['Base Color'].links[0].from_socket; a=nt.nodes.new('ShaderNodeAttribute'); a.attribute_name='c'; x=nt.nodes.new('ShaderNodeMix'); x.data_type='RGBA'; x.blend_type='MULTIPLY'; x.inputs[0].default_value=1; L(a.outputs['Color'],x.inputs[6]); L(s,x.inputs[7]); L(x.outputs[2],P.inputs['Base Color']); return m
def cmesh(name,V,F,C,m):
    o=kit.mesh_obj(name,V,F,m); a=o.data.color_attributes.new('c','FLOAT_COLOR','POINT'); setc(o,C); return o
def setc(o,C): o.data.color_attributes['c'].data.foreach_set('color',np.column_stack([C,np.ones(len(C))]).astype(np.float32).ravel())
def setv(o,V): o.data.vertices.foreach_set('co',np.asarray(V,np.float32).ravel()); o.data.update()
def grid(nu,nv): i=np.arange((nu-1)*nv).reshape(nu-1,nv)[:,:-1].ravel(); return np.column_stack([i,i+1,i+nv+1,i+nv])
def nz(P,fr,seed,n=8): r=np.random.default_rng(seed); return sum(np.sin(np.asarray(P)@r.normal(0,fr,np.asarray(P).shape[1])+r.uniform(0,6)) for _ in range(n))/n**.5
mix=lambda a,b,t:np.asarray(a)[None]*(1-t[:,None])+np.asarray(b)[None]*t[:,None]
def area3(): 
    cyc.area('k',(-7,-10,10),(0,0,0),5,1500,(1,.95,.9)); cyc.area('r',(8,3,9),(0,0,0),4,1100,(1,.66,.54)); cyc.area('f',(4,-12,-6),(0,0,0),8,480,(.88,.92,1))
rng=np.random.default_rng(5); _FRS,_OUT=list(FR),OUT
exec(open(ROOT+'/tools/bio.py').read())
exec(open(f'{HERE}/scenes/{SC}.py').read())
if PNG: scn.render.image_settings.file_format='PNG'
os.makedirs(os.path.dirname(_OUT) or '.',exist_ok=True)
for _f in _FRS:
    _p=_OUT%_f
    if os.path.exists(_p): continue
    frame(_f); _t=time.time(); _q=_p+'.tmp'+_p[-4:]; cyc.render(_q); os.rename(_q,_p); print('TIME',_f,round(time.time()-_t,1),flush=True)
