# sponge of bone beams (real 3D lattice). 0..159: oestrogen falls, beams thin and break
from skimage.measure import marching_cubes
n=(104,70,150); L=(7.4,4.6,11.); ax=[np.linspace(-l/2,l/2,k) for l,k in zip(L,n)]; X,Y,Z=np.meshgrid(*ax,indexing='ij'); q=R3(11); wx,wy,wz=[.42*sum(np.sin(X*a+Y*b+Z*c_+p) for a,b,c_,p in q.normal(0,.9,(5,4))+[0,0,0,1]) for _ in range(3)]
s=2.5; G=np.sin((X+wx)*s)*np.cos((Y+wy)*s)+np.sin((Y+wy)*s)*np.cos((Z+wz)*s*.62)+np.sin((Z+wz)*s*.62)*np.cos((X+wx)*s); wk=.5*sum(np.sin(X*a+Y*b+Z*c_+p) for a,b,c_,p in q.normal(0,1.5,(7,4))); O_=[None]; bn=F_('tb',(.90,.80,.60),bump=.35,nscale=5,mottled=.2,coat=.3); mw=F_('marr',(.80,.52,.20),coat=.5,bump=.2); fa=ball(mw,3); r=R3(3); view=std((1.2,-13.2,2.0),(0,0,0),fs=1.6,bg=(.10,.030,.024))
def frame(f):
    if O_[0]: bpy.data.objects.remove(O_[0])
    k=ss(f,20,150); th=.62-(1.02+.55*k*np.clip(wk,-.2,1.4)+.12*k)*0-.0; lev=.30+.78*k+.42*k*np.clip(wk,0,1.5); S=np.abs(G)*0+G-lev; ed=np.minimum.reduce([(l/2-np.abs(a))*3. for l,a in zip(L,(X,Y,Z))]); S=np.minimum(S,ed-.05); v,f_,_a,_b=marching_cubes(S,0); v=v/(A_(n)-1)*A_(L)-A_(L)/2; O_[0]=obj(v,f_[:,::-1],bn)
    m=O_[0].modifiers.new('s','SMOOTH'); m.iterations=3; m.factor=.5
