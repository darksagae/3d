# real contact in deoxy HbS (PDB 2HBS): valine 6 of one molecule enters the pocket of its neighbour. 26 s
C=S.strand_centre(); A=hbs(0,.7,1.25,'A'); B=hbs(1,.7,1.25,'B'); lights(.95)
va=[a for a in S.res_atoms('H',[6])]; po=S.res_atoms('B',[70,73,84,85,88]); W=lambda L:(np.array([a['p'] for a in L])-C)*K
pv,pp=W(va).mean(0),W(po).mean(0)
mpa=pm('patB',(.10,.28,.95),emis=.25); mpo=pm('patA',(.95,.50,.08),emis=.10); patch(B,W(va),4.6*K,[mpa]); patch(A,W(po),4.2*K,[mpo])
# more triangles are not needed: the surface step is 0.7 A
oA=kit.instance('oA',A); oB=kit.instance('oB',B); far=S.tet_data(1,K,2.2,2.4,'far'); far.materials.clear(); mf=pm('mf',(.40,.05,.05)); far.materials.append(mf); far.materials.append(mf)
ext=[]
for i in range(26):
    q=rng.uniform(-1,1,3); q/=np.linalg.norm(q); ext.append((kit.instance(f'e{i}',far,rot=tuple(rng.uniform(0,6,3))),q,rng.uniform(9,17)))
oB_c=(S.tet_centre(1)-C)*K; oA_c=(S.tet_centre(0)-C)*K; ax=oB_c-oA_c; ax/=np.linalg.norm(ax)
off=(pv+pp)/2+np.array([.0,.0,-.3]); off-=ax*(off@ax); view=off/np.linalg.norm(off); up=np.cross(ax,view); mid=(pv+pp)/2
cam=kit.camera(40)
from mathutils import Vector
def aim(n,loc): o=bpy.data.objects[n]; o.location=tuple(loc); o.rotation_euler=(Vector(tuple(mid))-o.location).to_track_quat('-Z','Y').to_euler()
aim('k',mid+view*9+up*7-ax*4); aim('r',mid-view*5+up*6+ax*6); aim('f',mid+view*8-up*7-ax*4)
haze(FOG,8,21)
BL=np.array((.10,.28,.95)); GO=np.array((1.,.45,.02))
def frame(f):
    t=f/FPS; sw=rin(f,6.0,8.0); r1=rin(f,9.5,13); r2=rin(f,15,19); gap=9*(1-r1)+1.9*r1; gap*=1-r2
    w=.05*np.array([math.sin(t),math.cos(.8*t),math.sin(.6*t+1)])*(1-r2); oA.location=tuple(-ax*gap+w); oB.location=tuple(-w*.6)
    c=BL*(1-sw)+GO*sw; P=mpa.node_tree.nodes; R=P['Color Ramp'] if 'Color Ramp' in P else [n for n in P if n.type=='VALTORGB'][0]
    for e in R.color_ramp.elements: e.color=(*c,1)
    P['Principled BSDF'].inputs['Emission Color'].default_value=(*c,1); P['Principled BSDF'].inputs['Emission Strength'].default_value=.03+.35*math.exp(-((t-7)/.6)**2)+.10*sw
    mpo.node_tree.nodes['Principled BSDF'].inputs['Emission Strength'].default_value=.08+.3*rin(f,12.5,13.5)*(.6+.4*math.sin(4*t))*(1-r2)
    for o,q,d in ext: o.location=tuple(mid-view*7+q*d+.2*np.array([math.sin(t*.7+d),math.cos(t*.6+d),0])); o.hide_render=bool(np.dot(np.array(o.location)-mid,view)>-4.5)
    th=math.radians(58*(1-rin(f,9,12.5))+14*math.sin(.12*t)); v=view*math.cos(th)-ax*math.sin(th)+up*.18; v/=np.linalg.norm(v)
    foc=(pv*.45+oB_c*.55)*(1-r1)+(mid-ax*gap*.5)*r1+(np.cross(ax,view)*0-np.cross(view,ax*.75+up*.66)*.0); dist=7.0+4.6*r1-6.2*rin(f,16.5,21)
    look(cam,tuple(foc+v*dist),tuple(foc),tuple(ax*.75+up*.66),fs=1.0)
