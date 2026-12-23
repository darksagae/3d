# inside the red cell: crowded haemoglobin -> one real molecule -> haem and oxygen. 18 s
surf,lig,low=oxy(); lights()
pts=[np.array([i*3.5,j*3.5,k*3.5])+rng.normal(0,.45,3) for i in range(-3,4) for j in range(-1,5) for k in range(-5,6) if not(i==j==k==0)]; rot=rng.uniform(0,6.28,(len(pts),3)); crowd=[kit.instance(f'n{i}',low,tuple(p),tuple(rot[i])) for i,p in enumerate(pts)]
cam=kit.camera(42); haze(FOG,12,30)
def alpha(m,a):
    nt=m.node_tree
    if 'TT' not in nt.nodes:
        O=[q for q in nt.nodes if q.type=='OUTPUT_MATERIAL'][0]; src=O.inputs[0].links[0].from_socket; T=nt.nodes.new('ShaderNodeBsdfTransparent'); M=nt.nodes.new('ShaderNodeMixShader'); M.name='TT'; lw=nt.nodes.new('ShaderNodeLayerWeight'); lw.inputs[0].default_value=.35; r=nt.nodes.new('ShaderNodeMapRange'); r.name='RR'; nt.links.new(lw.outputs['Facing'],r.inputs[0]); nt.links.new(r.outputs[0],M.inputs[0]); nt.links.new(T.outputs[0],M.inputs[1]); nt.links.new(src,M.inputs[2]); nt.links.new(M.outputs[0],O.inputs[0]); scn.cycles.transparent_max_bounces=12
    nt.nodes['RR'].inputs['To Min'].default_value=1-.93*a; nt.nodes['RR'].inputs['To Max'].default_value=1-.25*a
def frame(f):
    t=f/FPS; k=rin(f,3.5,7.5); op=rin(f,11,12.5)
    for i,o in enumerate(crowd):
        o.location=tuple(pts[i]*(1+1.5*k)+np.array([0,8.*k,0])+.14*np.array([math.sin(t*1.7+i),math.cos(1.3*t+i),math.sin(1.1*t+2*i)])); o.rotation_euler=tuple(rot[i]+.35*math.sin(t*.9+i))
    for o in surf+[l[0] for l in lig]: o.rotation_euler=(.35,0,.24*t)
    alpha(ma,op); alpha(mb,op)
    look(cam,(0,-(13-5.6*k-.8*op),1.2),(0,0,0),fs=.9)
