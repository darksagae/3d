# the heart inside its sac (front half of the sac cut away). MODE effusion: 0-140 fluid gathers slowly and the heart swings, 160-239 loop (two beats); tamp: 0-120 more pressure, the right side is pushed in, beats get weak, 160-199 loop; drain: 0-30 tight, 30-60 a needle enters under the breastbone, 60-170 fluid leaves and the right side opens again
MD=os.environ.get('MODE','effusion'); wall(); parts(['FMA7246'],val); parts(COR,cor); parts(CV,corv); aorta(); pulm_art(); cava(); HO=list(MOV); H0=[m[0] for m in HO]
AV_=np.vstack([m[1] for m in MOV if m[0].name.startswith('wall')]); cen=np.array([4.,0.,-6.]); 
# sac: a smooth shell at a fixed distance around the heart, narrow at the great vessels
nt_,nz_=150,110; th=np.linspace(0,2*np.pi,nt_); zc=np.linspace(-64,46,nz_); T2=cKDTree(AV_)
D_=AV_-cen; az=np.arctan2(D_[:,1],D_[:,0]); 
U=(np.arange(nt_)/(nt_-1))*2*np.pi; PH=np.linspace(.02,np.pi*.80,nz_); Ug,Pg=np.meshgrid(U,PH,indexing='ij'); DIR=np.stack([np.sin(Pg)*np.cos(Ug),np.sin(Pg)*np.sin(Ug),-np.cos(Pg)],-1).reshape(-1,3)
u_=D_/np.linalg.norm(D_,axis=1)[:,None]; rad=np.linalg.norm(D_,axis=1); TD=cKDTree(u_); RAD=np.array([rad[i].max() if len(i) else 40. for i in TD.query_ball_point(DIR,.16)])
R2=RAD.reshape(nt_,nz_)
from scipy.ndimage import gaussian_filter
R2=gaussian_filter(np.pad(R2,((20,20),(0,0)),mode='wrap'),(7,4),mode='nearest')[20:-20]; RAD=R2.ravel()
g_=lambda a,b:(lambda i:np.vstack([np.column_stack([i,i+1,i+b+1]),np.column_stack([i,i+b+1,i+b])]))(np.arange((a-1)*b).reshape(a-1,b)[:,:-1].ravel())
FA=g_(nt_,nz_); dy=DIR[:,1]; CUTY=-.10       # front (y<0) is open
rag=.05*np.sin(9*Ug.ravel())*0; keep=(dy>CUTY)|(DIR[:,2]>.93)
FS=FA[(dy[FA]>CUTY).all(1)]; sacm=mat('sac',(.78,.52,.42),rough=.34,bump=.35,nscale=2.2,mottled=.2,coat=.5); so=mesh('sac',np.zeros((nt_*nz_,3))+cen+DIR*RAD[:,None],FS[:,::-1],sacm); md=so.modifiers.new('t','SOLIDIFY'); md.thickness=.16; md.offset=1
import importlib
def seem(m,a0,a1):
    nt=m.node_tree; L=nt.links.new; O=[q for q in nt.nodes if q.type=='OUTPUT_MATERIAL'][0]; src=O.inputs[0].links[0].from_socket; lw=nt.nodes.new('ShaderNodeLayerWeight'); lw.inputs[0].default_value=.5; r=nt.nodes.new('ShaderNodeMapRange'); r.inputs['To Min'].default_value=a0; r.inputs['To Max'].default_value=a1; L(lw.outputs['Facing'],r.inputs['Value']); T=nt.nodes.new('ShaderNodeBsdfTransparent'); M=nt.nodes.new('ShaderNodeMixShader'); L(r.outputs[0],M.inputs[0]); L(T.outputs[0],M.inputs[1]); L(src,M.inputs[2]); L(M.outputs[0],O.inputs[0])
flm=cyc.flesh('fluid',(.86,.50,.16),sss=0,rough=.08,bump=.03,nscale=1.,mottled=.06,coat=.9); seem(flm,.13,.66); FF=FA[(dy[FA]<=CUTY+.06).any(1)]; fo=mesh('fluid',np.zeros((nt_*nz_,3))+cen+DIR*RAD[:,None],FF,flm)
if MD=='drain':
    nm=cyc.flesh('ndl',(.55,.57,.60),sss=0,rough=.2,bump=0,mottled=0,coat=.8); tm=cyc.flesh('tub',(.86,.62,.30),sss=0,rough=.25,bump=0,mottled=0,coat=.7); TIP=np.array([2.,-34.,-34.]); OUTD=np.array([-.30,-.62,-.72]); OUTD/=np.linalg.norm(OUTD); s_=np.linspace(0,1,30)[:,None]; NE=kit.instance('nd',kit.tube_mesh('nd',(s_*62*OUTD)*S,1.25*S,14)); NE.data.materials.clear(); NE.data.materials.append(nm); e=OUTD*62; tb=np.array([e,e*1.12+[0,-1,-4],e*1.2+[6,0,-16],e*1.2+[18,2,-34],e*1.2+[26,2,-62]]); P_,_=spline(tb,60); TU=kit.instance('tu',kit.tube_mesh('tu',P_*S,2.1*S,14)); TU.data.materials.clear(); TU.data.materials.append(tm)
    hub=cyc.flesh('hub',(.10,.28,.62),sss=0,rough=.3,bump=0,mottled=0,coat=.7); HB=kit.instance('hb',kit.tube_mesh('hb',(np.linspace(.90,1.06,12)[:,None]*62*OUTD)*S,2.7*S,16)); HB.data.materials.clear(); HB.data.materials.append(hub)
# where the soft right side is pushed in: free wall of the right atrium and right ventricle outflow
def dent(P):
    q=P-LVB; h=q@lax; u=h/LL; r=q-np.outer(h,lax); rr=np.linalg.norm(r,axis=1)+1e-6; er=r/rr[:,None]; side=er@ts; far=np.clip(rr-26,0,60); rvw=sm((side-.0)/.55)*sm((u+.05)/.2)*(1-sm((u-.8)/.25)); D1=-er*(far*rvw)[:,None]
    d=P-ra; dd=np.linalg.norm(d,axis=1); o_=d/(dd[:,None]+1e-6); lat=np.clip(-o_[:,0]*.9-o_[:,1]*.35+.15,0,1); D2=-d*(np.exp(-(dd/34)**6)*lat*.62*(P[:,2]<34))[:,None]; return D1,D2
DN={m[0].name:dent(m[1]) for m in HO}
lights((.15,-1,.1)); kit.look(cam,(1.6,-27.5,1.2),(.35,0,-.9),(0,0,1))
def state(f):      # fluid, squeeze on the right side, strength, swing
    if MD=='effusion': return ss_(f,6,140),0.,1.,ss_(f,60,140)
    if MD=='tamp': k=ss_(f,4,120); return 1.+.22*k,k,1-.55*k,1.
    k=ss_(f,62,168); return 1.22*(1-.93*k),1-ss_(f,62,120),.45+.55*k,1-ss_(f,70,150)
ss_=lambda f,a,b:float(sm((f-a)/(b-a)))
def frame(f):
    q,dn,w,sw=state(f); p=(f%40)/40; v,a=timing(p); 
    for o,P,V,A in HO:
        d1,d2=DN[o.name]; early=float(sm((p-.52)/.14)*(1-.45*sm((p-.80)/.18))+.55*(1-sm(p/.2))); X=P+w*v*V+a*A+dn*(.20+.34*early)*d1+dn*(.45+.55*early)*d2; o.data.vertices.foreach_set('co',(X*S).astype(np.float32).ravel()); o.data.update()
    an=sw*.085*math.sin(2*np.pi*f/80.); piv=np.array([0.,8,50])*S       # swings from the great vessels, one way in one beat, back in the next
    from mathutils import Matrix,Vector
    M=Matrix.Translation(Vector(piv))@Matrix.Rotation(an,4,'Y')@Matrix.Rotation(sw*.05*math.cos(2*np.pi*f/80.),4,'X')@Matrix.Translation(Vector(-piv))
    for o in H0: o.matrix_world=M
    lo=np.clip(-DIR[:,2]*.55+.62,0,1)*sm((DIR[:,2]*-1+.95)/.5); ex=2.6+q*(19.*lo+1.5); X=cen+DIR*(RAD+ex)[:,None]; so.data.vertices.foreach_set('co',(X*S).astype(np.float32).ravel()); so.data.update()
    XF=cen+DIR*(RAD+ex-.7)[:,None]; fo.data.vertices.foreach_set('co',(XF*S).astype(np.float32).ravel()); fo.data.update(); fo.hide_render=q<.03
    if MD=='drain':
        a_=ss_(f,28,58); ou=ss_(f,172,196)
        for o in (NE,TU,HB): o.location=tuple((TIP+OUTD*(46*(1-a_)+46*ou+5))*S); o.hide_render=f<26
