# the old factories: real liver and spleen, turning slowly (0-160); from 80 they take up the work again and grow
O=organ('gut'); C0=A_([0,-115,1118.]); K=1/21.; e=empty(); lv=F_('liv',(.46,.13,.09),bump=.22,nscale=1.2,coat=.45); sp=F_('spl',(.42,.10,.17),bump=.25,nscale=2,coat=.4)
L_=[]
for k,m,p in (('liv',lv,(-40,-60,1196.)),('spl',sp,(105,-62,1150.))): V,F=O[k]; o=obj((V-C0)*K,F,m); o.parent=e; L_.append((o,(V-C0)*K,None if p is None else (A_(p)-C0)*K))
view=std((.4,-24,2.4),(0,0,-.35),fs=30)
def frame(f):
    e.rotation_euler=(0,0,.10+.30*math.sin(2*np.pi*f/160)); g=ss(f,78,150)
    for (o,V,p),s in zip(L_,(.16,.62,0)):
        if p is not None: d=V-p; setv(o,p+d*(1+s*g*A_([1.,.8,1.])[None])*(1+.008*math.sin(2*np.pi*f/40)))
