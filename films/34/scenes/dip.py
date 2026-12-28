# a paper strip is dipped in urine and read. 0..26 it goes down, 26..44 stays, 44..78 comes up; 90..118 protein pad green, 122..150 blood pad dark green, 154..182 sugar pad brown
exec(open(HERE+'/lib.py').read()); from mathutils import Matrix
def plain(n,col,**k):
    m=bpy.data.materials.new(n); m.use_nodes=True; b=m.node_tree.nodes['Principled BSDF']; b.inputs['Base Color'].default_value=(*col,1); b.inputs['Roughness'].default_value=k.get('rough',.6); b.inputs['Alpha'].default_value=k.get('alpha',1); return m,b
t=np.linspace(0,2*np.pi,65); H=np.linspace(0,1,30)
def lathe(prof,m): P=A_(prof,float); V=np.stack([P[:,0][:,None]*np.cos(t),P[:,0][:,None]*np.sin(t),np.repeat(P[:,1][:,None],65,1)],-1).reshape(-1,3); return obj(V,grid(len(P),65),m)
BZ=-2.9; gl,_=plain('gls',(.90,.95,.97),rough=.08,alpha=.16); lathe([(0,BZ),(1.45,BZ),(1.52,BZ+.05),(1.72,BZ+2.9),(1.76,BZ+2.95),(1.70,BZ+2.95),(1.47,BZ+.12),(0,BZ+.10)],gl); lathe([(1.70+.06*math.cos(a),BZ+2.95+.05*math.sin(a)) for a in np.linspace(0,2*np.pi,12)],plain('rim',(.92,.95,.97),rough=.15,alpha=.6)[0])
ur,_=plain('ur',(.95,.66,.10),rough=.06,alpha=.50); SZ=BZ+1.95; lathe([(0,BZ+.13),(1.44,BZ+.13),(1.62,SZ),(1.60,SZ+.03),(0,SZ)],ur)
obj(A_([[-14,-6,BZ-.02],[14,-6,BZ-.02],[14,7,BZ-.02],[-14,7,BZ-.02]],float),A_([[0,1,2,3]]),plain('tab',(.30,.34,.36),rough=.5)[0]); obj(A_([[-14,7,-9],[14,7,-9],[14,7,14],[-14,7,14]],float),A_([[0,1,2,3]]),F_('wall',(.26,.36,.38),bump=.15,nscale=1.,mottled=.25,coat=0,rough=.9))
def box(c,s,m,par): v=A_([[x,y,z] for x in(-1,1) for y in(-1,1) for z in(-1,1)],float)*A_(s)/2+A_(c); o=obj(v,A_([[0,1,3,2],[4,6,7,5],[0,4,5,1],[2,3,7,6],[0,2,6,4],[1,5,7,3]]),m); o.parent=par; bv=o.modifiers.new('b','BEVEL'); bv.width=.03; bv.segments=3; return o
E_=empty(); box((0,0,0),(.62,.05,5.2),plain('strip',(.95,.95,.93),rough=.5)[0],E_)
C0=[(.94,.86,.30),(.93,.72,.20),(.30,.74,.72),(.95,.88,.80)]; C1=[(.22,.58,.30),(.06,.26,.14),(.42,.20,.07),(.95,.88,.80)]; TT=[(90,118),(122,150),(154,182),(0,1)]; PD=[]
for i in range(4): m,b=plain(f'pad{i}',C0[i],rough=.8); box((0,-.045,-2.3+.62*i),(.52,.07,.46),m,E_); PD.append(b)
st=plain('steel',(.62,.65,.68),rough=.22)[0]; st.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=.9
for s_ in (1,-1):   # forceps hold the top of the strip
    P=curve([[-.12,s_*.055,2.02],[.35,s_*.075,2.35],[1.4,s_*.30,3.2],[3.0,s_*.42,4.45],[5.0,s_*.20,6.0]],70); inst(tubedr(P,np.linspace(.055,.15,70),st,16),par=E_)
dr=[inst(ball(glow('dro',(1.,.68,.10),.15),3)) for _ in range(3)]
view=std((.5,-12,2.2),(0,0,.15),fs=24,bg=(.05,.06,.065))
def frame(f):
    d=ss(f,2,26)*(1-ss(f,44,78)); z=3.35-1.95*d; z=3.35*(1-0)-2.95*d if f<=44 else (2.72+(.40-2.72)*d); sw=.03*math.sin(f*2*np.pi/80)*(1-d); E_.location=(-.05,-.05,z); E_.rotation_euler=(.0,sw,0)
    for b,c0,c1,(a,e) in zip(PD,C0,C1,TT): k=ss(f,a,e)*(f>85); b.inputs['Base Color'].default_value=(*(A_(c0)*(1-k)+A_(c1)*k),1)
    for i,o in enumerate(dr): t0=66+i*9; k=(f-t0)/16.; o.hide_render=not 0<k<1; put(o,(-.05,-.15-.6*(f>60)*.0,2.72-2.75-1.9*max(k,0)**2),s=.055)
