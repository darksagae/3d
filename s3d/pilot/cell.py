# one see-through red cell: fibres lengthen and force the membrane into a sickle; oxygen reverses it, until the membrane is damaged. 20 s
sys.path.insert(0,'/home/claude/s3d'); X,Fc=S.cell_grid(150,80); Rc=1.5; Fp=S.fibre_paths(34)
def seem(name,col,a0,a1,bump,ns,pw=1.3,rough=.34):
    m=cyc.flesh(name,col,sss=0,rough=rough,bump=bump,nscale=ns,mottled=.25,coat=.35,nscale2=1.6); nt=m.node_tree; Lk=nt.links.new; P_=nt.nodes['Principled BSDF']; O=[q for q in nt.nodes if q.type=='OUTPUT_MATERIAL'][0]
    lw=nt.nodes.new('ShaderNodeLayerWeight'); lw.inputs[0].default_value=.5; pw_=nt.nodes.new('ShaderNodeMath'); pw_.operation='POWER'; pw_.inputs[1].default_value=pw; Lk(lw.outputs['Facing'],pw_.inputs[0]); mr=nt.nodes.new('ShaderNodeMapRange'); mr.name='RR'; Lk(pw_.outputs[0],mr.inputs['Value']); mr.inputs['To Min'].default_value=a0; mr.inputs['To Max'].default_value=a1
    T=nt.nodes.new('ShaderNodeBsdfTransparent'); M=nt.nodes.new('ShaderNodeMixShader'); Lk(mr.outputs[0],M.inputs[0]); Lk(T.outputs[0],M.inputs[1]); Lk(P_.outputs[0],M.inputs[2]); Lk(M.outputs[0],O.inputs[0]); return m
mc=seem('mc',(.62,.030,.024),.85,1.,.22,9); mfib=pm('mfib',(.80,.34,.24),rough=.3,bump=.5,ns=30,emis=.08); scn.cycles.transparent_max_bounces=12
cell=kit.mesh_obj('cell',X*Rc,Fc,mc); fo=[kit.mesh_obj(f'fb{i}',*S.tube_vf(S.fibre_pts(p,0,.02),.012,8),mfib) for i,p in enumerate(Fp)]
gr=cyc.flesh('rbg',(.40,.010,.012),sss=0,rough=.5,bump=.2,nscale=12,mottled=.3,coat=0,nscale2=2.); bgc=[]
bm=kit.mesh_obj('bgm',X*Rc,Fc,gr,link=False).data; bs=kit.mesh_obj('bgs',S.sickled(X,1.,1.62,.29,.62,.21)*Rc,Fc,gr,link=False).data
for i in range(16): bgc.append((kit.instance('b',bm if i%3 else bs),np.array([rng.uniform(-7,7),rng.uniform(5,13),rng.uniform(-10,10)]),rng.uniform(0,6,3)))
lights(1.15); cam=kit.camera(46); haze(FOG,9,24)
M0=S.rotm('x',math.radians(62))
def frame(f):
    t=f/FPS; k=rin(f,3.6,8.0)*(1-rin(f,9.6,11.4))+rin(f,12.2,13.8)*(1-.22*rin(f,14.4,15.6)*(1-rin(f,16.4,17.4)))*(1 if t>11.6 else 0); g=rin(f,2.6,7.4)*(1-rin(f,9.2,10.8))+(rin(f,11.8,13.4)*(1-.45*rin(f,14.2,15.4)*(1-rin(f,16.2,17.2))) if t>11.5 else 0)
    dm=rin(f,12.,16.); V=S.sickled(X,k,1.62,.31,.62,.23)*Rc
    # membrane trembles while the fibres push; spicules after repeated cycles
    V*=1+.012*np.sin(9*X[:,0]*2+3*t)[:,None]*k*(1-k)*4; M=S.rotm('z',.18*t-.5)@S.rotm('y',.25*math.sin(.4*t)); V=V@M.T@M0.T
    kit.set_verts(cell,V); cell.data.update()
    sh=rin(f,1.2,2.6); mc.node_tree.nodes['RR'].inputs['To Min'].default_value=.90-.72*sh; mc.node_tree.nodes['RR'].inputs['To Max'].default_value=1-.10*sh
    B=[n for n in mc.node_tree.nodes if n.type=='BUMP'][0]; B.inputs['Strength'].default_value=.22+.5*dm
    for i,p in enumerate(Fp):
        q=S.fibre_pts(p,k,max(.02,g),L=1.50,W=.215,tz=.13); vv,_=S.tube_vf(q,.017*(g>.03)+.0005,8); kit.set_verts(fo[i],np.asarray(vv)*Rc@M.T@M0.T); fo[i].data.update(); fo[i].hide_render=bool(g<.03)
    for o,p,r in bgc: o.location=tuple(p+np.array([.25*t,0,-.12*t])); o.rotation_euler=tuple(r+.12*t)
    look(cam,(0,-10.2+.5*rin(f,2,9),.5),(0,0,0),fs=.7)
