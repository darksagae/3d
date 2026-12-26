# four chambers cut open, one beat = 40 frames. MODE pump (healthy, loop 0-39); ms narrow mitral valve; mr leaking mitral valve; hcm thick septum; emf scar in the apex. All others 0-199: change until 120, loop 160-199
MD=os.environ.get('MODE','pump')
wall(NC,base); keepb=lambda V:(V-base)@NC<1.5; PL=[(base+NC*1.0,NC)]
val2=mat('val2',(.88,.74,.60) if MD in('pump','hcm') else (.90,.80,.70),rough=.36,nscale=2.4,bump=.3,mottled=.16); avvalve('FMA7235',mv,11,26,val2); tricuspid(); [vessel([k],pap,[(base+NC*.3,NC)]) for k in PAP]; parts(COR,cor,keepb); parts(CV,corv,keepb); vessel(['FMA66643'],pve,[((0,0,44),(0,0,1)),((52,0,0),(1,0,0)),((-48,0,0),(-1,0,0)),((0,64,0),(0,1,0)),((0,0,-14),(0,0,-1))]+PL,1); cava(PL)
WO=[o for o in scn.objects if o.name.startswith('wall')][0]; WV=[m[1] for m in MOV if m[0]==WO][0]; _f=np.empty(len(WV),np.float32); WO.data.attributes['fat'].data.foreach_get('value',_f); _f*=np.linalg.norm(WV-(la+[-6,0,3]),axis=1)>40; WO.data.attributes['fat'].data.foreach_set('value',_f)
step=26.
flow('ri',[(-34,8,30),(-32,6,16),(-27,2,2),(-14,-6,-11),(0,-14,-22),(14,-22,-32),(26,-27,-38)],[8,9,9,8,8,6,3],dark(),lambda ph:ADV[1],nl=64,size=1.3,step=step,fade=(.13,.98))
flow('li',[(-4,33,24),(6,33,19),(17,29,8),(21,20,-10),(28,6,-22),(36,-8,-30),(44,-20,-36)],[6,9,9,8,8,7,3],brt(),lambda ph:ADV[0],nl=64,size=1.3,step=step,fade=(.05,.98))
if MD in('ms','emf'):       # blood waits in the big atrium
    flow('wait',[(-9,33,11),(-3,35,17),(6,34,18),(12,32,13),(7,31,7),(-3,33,6),(-9,33,11.5)],[6.5]*7,brt(),lambda ph:ADV[2],nl=46,size=1.3,step=30,seed=8,fade=(.0,1.))
if MD=='mr': flow('jet',[(33,2,-22),(26,12,-14),(20,22,-6),(12,29,4),(2,33,12),(-8,33,20),(-14,31,28)],[8,5,2.6,2.8,4.5,7,8],brt(),lambda ph:ADV[2],nl=52,size=1.2,step=40,seed=9,fade=(.03,.97))
if MD=='hcm': flow('out',[(42,-16,-33),(33,-9,-23),(22,-1,-12),(13,5,-2),(8,6,6)],[7,6,4.5,4,4],brt(),lambda ph:ADV[2],nl=46,size=1.2,step=34,seed=9,fade=(.05,.93))
SCB=[]
if MD=='emf':      # pale scar that fills both tips, cut by the same plane
    sc_=mat('scar',(.86,.74,.66),rough=.45,bump=.5,nscale=3.4,mottled=.28,coat=.25); q=np.cross(lax,ts)
    for c_,ax_,sz in ((LVB+lax*LL*.62,lax,(14,14,17)),(np.array([13.,-21,-31]),lax,(10,11,14))):
        v,f=kit.icosphere_pts(5); v=np.array(v,float); f=np.array(f,np.int32); nz_=1+.10*noise(v*10,.22,3)+.05*noise(v*10,.6,5); v=v*nz_[:,None]; M=np.stack([ts,q,ax_]); P=c_+(v*np.array(sz))@M; V2,F2=slicepart(P,f,[(base-NC*.5,NC)]); o=moving(mesh('scr',V2,orient(V2,F2),sc_),V2); SCB.append((o,V2,c_+lax*sz[2]*.7))
lights(NC); ct=np.array((.9,.1,-1.5)); kit.look(cam,tuple(ct+NC*18.5),tuple(ct),(0,.25,1)); ADV=[0.,0.,0.]
def kk(f,a=8,b=120): return float(sm((f-a)/(b-a))) if MD!='pump' else 0.
def frame(f):
    k=kk(f); nb=int(f//40); ph=(f%40)/40; full=nb+fillp(ph)
    def acc(rate): return sum(rate(kk(b*40+20)) for b in range(nb))+rate(kk(nb*40+20))*fillp(ph)
    sys_=float(sm((ph-.24)/.34)); 
    if MD=='pump': ADV[0]=ADV[1]=fillp(ph)
    if MD=='ms': MK.update(la=k*1.0,w=1-.18*k,ra=.35*k); MV_.update(hi=1-.72*k,tk=1.1*k); ADV[0]=acc(lambda q:1-.45*q); ADV[1]=acc(lambda q:1.); ADV[2]=f/160.; r,r0=RADS['li']; u=np.linspace(0,1,len(r)); r[:]=r0*(1-.70*k*np.exp(-((u-.52)/.10)**2)-.25*k*sm((u-.5)/.3))
    if MD=='mr': MK.update(la=.85*k,dil=.42*k); MV_.update(lo=.42*k,tk=.5*k); ADV[0]=acc(lambda q:1.); ADV[1]=full; ADV[2]=nb+sys_; MK['n']=1.; JET=k
    if MD=='hcm': MK.update(sep=k,la=.45*k,hyp=.25*k); MV_.update(sam=9.*k); ADV[0]=acc(lambda q:1-.3*q); ADV[1]=full; ADV[2]=nb+sys_
    if MD=='emf': MK.update(la=.9*k,ra=1.*k,w=1-.35*k,hyp=.0); MV_.update(tlo=.30*k,lo=.18*k); MK['fe']=.98-.27*k; ADV[0]=acc(lambda q:1-.5*q); ADV[1]=acc(lambda q:1-.5*q); ADV[2]=f/160.
    beat(ph)
    if MD in('mr','ms','emf') : 
        for o in scn.objects:
            if o.name.startswith('jet'): e=k*float(sm((ph-.20)/.08)*(1-sm((ph-.72)/.14))); o.scale=tuple(np.array(o.scale)*max(e,1e-3)); o.hide_render=o.hide_render or e<.02
            if o.name.startswith('wait'): e=float(sm(k*1.4)); o.scale=tuple(np.array(o.scale)*max(e,1e-3)); o.hide_render=o.hide_render or e<.02
    if MD=='hcm':
        for o in scn.objects:
            if o.name.startswith('out'): e=float(sm((ph-.20)/.08)*(1-sm((ph-.60)/.12))); o.scale=tuple(np.array(o.scale)*max(e,1e-3)); o.hide_render=o.hide_render or e<.02
    for o,P,c in SCB:
        a=np.empty(len(P)*3,np.float32); o.data.vertices.foreach_get('co',a); a=a.reshape(-1,3); c0=(c+0)*S; o.data.vertices.foreach_set('co',(c0+(a-c0)*max(k,.01)).ravel().astype(np.float32)); o.data.update()
