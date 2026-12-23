# top of a real femur, sawn open: hard shell outside, sponge of beams along the lines of force inside. 0..119 slow turn (loop). MODE=osteo: thin
MD=os.environ.get('MODE','norm'); V,F=organ('bones')['fem']; C0=A_([-85,-78,775.]); K=1/15.; YC=-84.; V1,F1=clipmesh(V,F,1,YC,1); k=(V1[:,2]>640); F1=F1[k[F1].all(1)]; bn=F_('bone',(.90,.82,.66),bump=.3,nscale=2.4,mottled=.18,coat=.2); e=empty(); o=obj((V1-C0)*K,F1,bn); o.parent=e
X,Z,H=capface([(V,F)],1,YC,(-146,-32),(640,846),(620,1100)); H=H[0]
from scipy.ndimage import distance_transform_edt,gaussian_filter
dx=X[1]-X[0]; D=distance_transform_edt(H)*dx; Xg,Zg=np.meshgrid(X,Z,indexing='ij'); hd=np.array([-62.,820.]); sh=np.clip((Zg-690)/60,0,1); cw=1.8+4.6*(1-sh); cw=cw*(.55 if MD=='osteo' else 1.)
q=R3(5); W1=np.hypot(Xg+150,Zg-742); W2=np.hypot(Xg+20,Zg-712); wv=sum(np.sin(Xg*q.normal(0,.17)+Zg*q.normal(0,.17)+q.uniform(0,6)) for _ in range(8)); t1=np.abs(np.sin(W1*.80+1.5*wv)); t2=np.abs(np.sin(W2*.86+1.5*wv+1)); th=.30 if MD!='osteo' else .13; beam=np.maximum(sm((th-t1)/.12),sm((th*1.0-t2)/.12)*(1 if MD!='osteo' else .5)); mar=np.clip((Zg-700)/40,0,1); beam=beam*mar; cort=sm((cw-D)/.8); B_=np.maximum(cort,beam)
c=mix((.50,.13,.10),(.94,.86,.70),B_.ravel()); c=c*(1+.05*nz(np.column_stack([Xg.ravel(),Zg.ravel()]),.4,3))[:,None]; dep=(1-B_)*5.0/15*mar+(1-B_)*(1-mar)*.5; G=grid(620,1100); G=G[H.ravel()[G].all(1)]; P=np.column_stack([(Xg.ravel()-C0[0])*K,(YC-C0[1])*K+.02+.55*dep.ravel(),(Zg.ravel()-C0[2])*K]); fo=cmesh('face',P,G,c,vmat('bf',rough=.5,bump=.25,ns=8,coat=.2)); fo.parent=e
view=std((.3,-19.5,1.6),(-.1,0,-.3),fs=30)
def frame(f): e.rotation_euler=(0,0,.28*math.sin(2*np.pi*f/120))
