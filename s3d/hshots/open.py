exec(open('/home/claude/s3d/hshots/four.py').read().split('lights(NC)')[0])
k0=len(MOV); wall(-NC,base); PM=[(base-NC*.5,-NC)]; parts(COR,cor,lambda V:(V-base)@NC>=1.5); parts(CV,corv,lambda V:(V-base)@NC>=1.5); aorta(PM); pulm_art(PM); cava(PM); LIFT=[m[0] for m in MOV[k0:]]
lights((.15,-1,.1)); L0={o.name:(np.array(o.location),o.rotation_euler.to_quaternion()) for o in bpy.data.objects if o.type=='LIGHT'}; lights(NC); L1=[o for o in bpy.data.objects if o.type=='LIGHT' and o.name not in L0]
for n in L0: o=bpy.data.objects[n]; o['e']=o.data.energy
for o in L1: o['e']=o.data.energy
def frame(f):
    beat((f%20)/20); u=float(sm(f/44)); c=float(sm((f-4)/42)); d=float(sm((f-2)/40)); 
    for o in LIFT: o.location=tuple(NC*d*11+np.array([0,0,1.])*d*9); o.rotation_euler=(-.7*d,0,0); o.hide_render=f>=46
    for n in L0: o=bpy.data.objects[n]; o.data.energy=o['e']*(1-c)
    for o in L1: o.data.energy=o['e']*c
    p0,t0=np.array([2.5,-27,3.2]),np.array([.5,0,1.6]); t1=np.array([.6,.1,-.1]); p1=t1+NC*21.5; q=p0-t0; r=p1-t1; w=np.arccos(q@r/np.linalg.norm(q)/np.linalg.norm(r)); dr=(np.sin((1-c)*w)*q/np.linalg.norm(q)+np.sin(c*w)*r/np.linalg.norm(r))/np.sin(w); t=t0*(1-c)+t1*c; kit.look(cam,tuple(t+dr*(np.linalg.norm(q)*(1-c)+np.linalg.norm(r)*c)),tuple(t),(0,.25*c,1))
