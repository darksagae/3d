# flat glowing picture (X-ray film, echo screen): grid of points with their own colour, seen from the front
def screen(nx,nz,x0,x1,z0,z1):
    m=bpy.data.materials.new('scr'); m.use_nodes=True; nt=m.node_tree; nt.nodes.clear(); a=nt.nodes.new('ShaderNodeVertexColor'); a.layer_name='c'; e=nt.nodes.new('ShaderNodeEmission'); u=nt.nodes.new('ShaderNodeOutputMaterial'); nt.links.new(a.outputs[0],e.inputs[0]); nt.links.new(e.outputs[0],u.inputs[0])
    X,Z=np.meshgrid(np.linspace(x0,x1,nx),np.linspace(z0,z1,nz),indexing='ij'); return cmesh('scr',np.stack([X,0*X,Z],-1).reshape(-1,3),grid(nx,nz),np.zeros((nx*nz,3)),m),X,Z
