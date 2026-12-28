# the foot lifts normally (0-30), then drops and will not lift (34-84); it turns to show the sole (92-128); a stone presses (128-172) and the ulcer opens (150-215); hold to 240
exec(open(HERE+'/lib.py').read()); H=[None]; PCN=A_([2.10,-.50,-1.36])
world(col=(.28,.17,.15),k=.85,bg=(.030,.016,.018)); cyc.area('k',(-6,-10,8),(0,0,-1),4,1600,(1,.95,.88)); cyc.area('r',(8,6,6),(0,0,-1),4,1100,(1,.72,.58)); cyc.area('f',(5,-12,-6),(0,0,-1),8,480,(.86,.91,1)); c_=kit.camera(44); c_.data.dof.use_dof=False; kit.look(c_,(.4,-14.,.6),(.2,0,-.3))
st_=inst(ball(F_('stone',(.30,.28,.25),rough=.8,bump=.5,nscale=9,coat=0),4,(.22,.18,.15),b=.22,fr=5,seed=3))
def sole(f,w):
    def ex(P,M,c):
        d=np.linalg.norm((P-PCN)*A_([1,1.08,.8]),axis=1)*(1+.12*nz(P,5,6)); red=1-sm((d-.40)/.24); k=ss(f,134,168); c=paint(c,red*.7*k*(P[:,2]<-.95),(.50,.12,.09)); cal=np.exp(-((d-.40)/.07)**2)*ss(f,165,205)*(P[:,2]<-.95); c=paint(c,cal*.8,(.72,.55,.38))
        o=ss(f,150,168)*(1-sm((d-.30*w**.5)/.05))*(w>0); c=paint(c,o,(.42,.030,.028)); dp=(P[:,2]-PCN[2]); return paint(c,o*np.clip((dp-.13)/.10,0,1)*np.clip(.55+.8*nz(P,9,4),0,1),(.74,.60,.36))
    return ex
def frame(f):
    lift=ss(f,2,26); dr=-.22*lift+(.22+.72)*ss(f,34,82); w=ss(f,152,214); t=ss(f,92,128)
    V,F,J=foot(dr-.55*t,curl=.15+.20*ss(f,40,82)*(1-.6*t),pit=w,leg=8.); H[0]=handobj(H[0],V,F,footcol(V,F,J,sole(f,w))); o=H[0]
    Rm=Matrix.Rotation(math.radians(-62*t),4,'Y')@Matrix.Rotation(math.radians(-74*t),4,'X')@Matrix.Rotation(math.radians(8*(1-t)),4,'Z'); L=Matrix.Translation((-.75*(1-t)-.35*t,-4.2*t,-.35*(1-t)-1.0*t)); o.matrix_world=L@Rm
    p=(J[1]@(PCN+A_([0,0,-.10]))); n=J[1]@A_([0,0,-1.]); a=ss(f,122,140)*(1-ss(f,176,196)); q=A_(p)+n*((1-a)*.8+.05*(1+math.sin(f*.55))*(.5 if a>.95 else 0)-.02); st_.matrix_world=Matrix.Translation((6.5*(1-a),-1.*(1-a),-2.5*(1-a)))@L@Rm@Matrix.Translation(tuple(q)); st_.hide_render=a<.01
