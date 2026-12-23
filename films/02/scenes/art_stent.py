# frames 0..160: a metal stent opens, pushes the plaque back into the wall and stays; blood returns
exec(open(f'{HERE}/scenes/_artery.py').read()); sp=cells(95)
mt=cyc.flesh('mt',(.62,.66,.70),sss=0,rough=.22,bump=.02,nscale=3,mottled=.02,coat=.3); mt.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=1.
ZN,ZP,RG=16,161,17; tz=np.linspace(0,2*np.pi,ZP)
def struts(r0,H):
    P=[]
    for g in range(RG):
        x=-3.6+g*.47+.24*np.sin(ZN/2*tz+(np.pi if g%2 else 0)); P.append((x,tz))
    for g in range(0):
        for k in range(0,8,2): a=(k+(g%2))/8*2*np.pi+np.pi/16; P.append((np.linspace(-3.6+g*.62+(.24 if g%2==0 else -.24)*0,-3.6+(g+1)*.62,6),np.full(6,a)))
    return P
PS=struts(1,0); OB=[]
for x,a in PS: me=kit.tube_mesh('st',np.column_stack([x,np.cos(a),np.sin(a)]),.045,6); me.materials.clear(); me.materials.append(mt); OB.append((kit.instance('st',me),me,x,a))
def tube(c,rad,nseg=6):
    T=np.gradient(c,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; up=np.column_stack([np.zeros(len(c)),c[:,1],c[:,2]]); up/=np.linalg.norm(up,axis=1)[:,None]+1e-9; B=np.cross(T,up); B/=np.linalg.norm(B,axis=1)[:,None]+1e-9; N=np.cross(B,T); t=np.arange(nseg)/nseg*2*np.pi; return (c[:,None]+rad*(np.cos(t)[None,:,None]*N[:,None]+np.sin(t)[None,:,None]*B[:,None])).reshape(-1,3)
SO=[]
for o,me,x,a in OB:
    bpy.data.objects.remove(o); n=len(x); i=np.arange(n-1)[:,None]*6+np.arange(6)[None]; j=np.arange(n-1)[:,None]*6+(np.arange(6)[None]+1)%6; SO.append((kit.mesh_obj('s',np.zeros((n*6,3)),np.stack([i,j,j+6,i+6],-1).reshape(-1,4),mt),x,a))
def frame(f):
    k=float(sm((f-30)/60)); s=dict(H=.92-.66*k,streak=1,core=1); setart(s); rs=.62+(1.50-.62)*k; cy=(1-k)*.78
    for o,x,a in SO: 
        wall=np.array([float(lum(np.array(q),np.array((b+np.pi)%(2*np.pi)-np.pi),s)) for q,b in zip(x,a)]); r=np.minimum(rs,wall-.05) if k>.6 else np.full(len(x),rs)
        off=np.array([0,-math.cos(PH0),-math.sin(PH0)])*cy; setv(o,tube(np.column_stack([x,r*np.cos(a),r*np.sin(a)])+off*0,.045))
    flow((f%40)/40,s,sp)
    if f<70:
        for q,(o,*_) in enumerate(lanes): o.hide_render=o.hide_render or q%4!=0
    view()
