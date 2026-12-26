# a sheet of heart muscle, waves from sim_sheet.py. MODE ok: 0-159 two waves, each dies at the edge; ring: 0-269 an early beat at 48 turns round the scar again and again; ablate: 0-149 the wire burns a line from 64 to 98 and the circle ends
MD=os.environ.get('MODE','ring'); W_=np.load(HERE+'/waves.npz'); K='ok' if MD=='ok' else 'abl'; OFF=232 if MD=='ablate' else 0; UU,VV=W_[K+'_u'],W_[K+'_v']; NX,NY=UU.shape[1:]; r=R3(3)
x=np.linspace(-2.75,2.75,NX); z=np.linspace(3.35,-3.55,NY); Xg,Zg=np.meshgrid(x,z,indexing='ij'); P2=np.column_stack([Xg.ravel(),Zg.ravel()]); fib=.5+.5*np.sin(Xg.ravel()*17+2.2*nz(P2,.7,3)+1.5*np.sin(Zg.ravel()*.9)); st=.5+.5*np.sin(Zg.ravel()*46+nz(P2,2.,4)*1.5); IX,IY=np.meshgrid(np.arange(NX),np.arange(NY),indexing='ij'); rs=np.hypot(IX-75,IY-98).ravel()
bas=np.tile(A_([.40,.055,.050]),(NX*NY,1))*(.72+.40*fib+.10*st+.08*nz(P2,1.3,5))[:,None]; scar=(1-sm((rs+2.2*nz(P2,2.2,7)-26)/4)) if MD!='ok' else 0*rs; slow=(sm((IX-70)/14.)*(1-sm((np.abs(IY-98)-20)/20.))).ravel()*(MD!='ok'); bas=paint(bas,.38*slow*(.6+.4*nz(P2,2.5,8)),(.62,.42,.34)); bas=paint(bas,scar,A_([.72,.52,.44])*(1+.16*nz(P2,3.,9)+.10*nz(P2,9.,2))[:,None])
y0=.10*np.sin(Xg.ravel()*.8+.5)*np.cos(Zg.ravel()*.6)-.05*fib-.05*scar*(1+nz(P2,3.,2))
m=vmat('mus',rough=.38,bump=.18,ns=9,coat=.4,mott=.05); nt=m.node_tree; B=nt.nodes['Principled BSDF']; at=nt.nodes.new('ShaderNodeAttribute'); at.attribute_name='e'; nt.links.new(at.outputs['Color'],B.inputs['Emission Color']); B.inputs['Emission Strength'].default_value=1.
S=cmesh('sheet',np.column_stack([Xg.ravel(),y0,Zg.ravel()]),grid(NX,NY)[:,::-1],bas,m); ea=S.data.color_attributes.new('e','FLOAT_COLOR','POINT'); er_=F_('edge',(.42,.07,.06),bump=.3,nscale=8,coat=.3)
iB=np.r_[np.arange(NX)*NY,(NX-1)*NY+np.arange(NY),(np.arange(NX)*NY+NY-1)[::-1],np.arange(NY)[::-1]]; n_=len(iB); BR=obj(np.zeros((2*n_,3)),np.column_stack([np.arange(n_-1),np.arange(1,n_),np.arange(1,n_)+n_,np.arange(n_-1)+n_]),er_)
if MD=='ablate':
    tm=F_('cath',(.10,.20,.46),rough=.35,bump=0,coat=.6); tp=F_('tip',(.80,.80,.82),rough=.15,bump=0,coat=.9); CT=obj(np.zeros((90*14,3)),grid(90,14),tm); TI=[obj(np.zeros((20*14,3)),grid(20,14),tp) for _ in range(3)]; smo=glow('hot',(1.,.36,.08),2.2); HO=inst(ball(smo,3),(0,0,0))
view=std((2.6,-12.4,3.4),(.05,0,-.35),lens=42,fs=14)
def tb(P,R,n=14): T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.cross(T,[.2,.3,1.]); N/=np.linalg.norm(N,axis=1)[:,None]; Bn=np.cross(T,N); a=np.linspace(0,2*np.pi,n); return (P[:,None]+np.broadcast_to(R,len(P))[:,None,None]*(np.cos(a)[None,:,None]*N[:,None]+np.sin(a)[None,:,None]*Bn[:,None])).reshape(-1,3)
from scipy.ndimage import gaussian_filter
def frame(f):
    g=min(f+OFF,len(UU)-1); u=gaussian_filter(UU[g].astype(float)/255,.8).ravel(); v=gaussian_filter(VV[g].astype(float)/255,.8).ravel(); c=paint(bas,np.clip(v*1.35,0,1)*(1-u)*.62*(1-scar),(.10,.075,.17)); c=paint(c,u*.8,(1.,.62,.16)); les=0*u
    if MD=='ablate':
        q=np.clip((g-296)/34.,0,1); x1=(75-26+4)-q*(75-26+5); les=((IX.ravel()<53)&(IX.ravel()>x1))*(1-sm((np.abs(IY.ravel()-98+1.2*np.sin(IX.ravel()*.5))-3.6)/2.2)); c=paint(c,les*.95,(.88,.80,.70)); u=u*(1-les)
    setc(S,c); ea.data.foreach_set('color',np.column_stack([u[:,None]**1.3*A_([1.25,.55,.09]),np.ones(len(u))]).astype(np.float32).ravel())
    pull=.05*gaussian_filter(UU[max(0,g-5)].astype(float)/255,3).ravel(); Y=y0-pull*2.2-.05*les; Q=np.column_stack([Xg.ravel(),Y,Zg.ravel()]); setv(S,Q); setv(BR,np.vstack([Q[iB],Q[iB]+[0,.42,0]]))
    if MD=='ablate':
        a=ss(f,26,60)*(1-ss(f,104,136)); x1=float(np.interp(np.clip(53-q*54,0,149),np.arange(NX),x)); T_=A_([x1,-.10,float(z[98])])+A_([-1.2,-3.6,1.6])*(1-a); s=np.linspace(0,1,90)[:,None]; d=A_([-.35,-.72,.60]); d/=np.linalg.norm(d); C=T_+d*s*7.+A_([-1.6,0,1.3])*s**2.2*2.; setv(CT,tb(C,.115)); 
        for i,o in enumerate(TI): w=np.linspace([0,.055,.10][i],[.036,.068,.113][i],20)[:,None]; P=T_+d*w*7.+A_([-1.6,0,1.3])*w**2.2*2.; rr=np.full(20,.128); rr[:6]*=np.sqrt(np.linspace(.02,1,6)) if i==0 else 1; setv(o,tb(P,rr))
        hot=float(0<q<1); put(HO,tuple(T_+A_([0,-.03,0])),s=.17*(1+.15*math.sin(f*1.7))); hide(HO,not hot); hide(CT,a<.02); [hide(o,a<.02) for o in TI]
