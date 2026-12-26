# film 51 shared parts: sperm with a beating tail (ready-made phases), egg with its coat, embryo cells
SPH=16; _sp={}
def spermd(L=1.,slow=1.):   # head points to +x. returns SPH meshes, one per phase of the beat
    if L in _sp: return _sp[L]
    m=F_('spm',(.90,.88,.96),rough=.35,bump=.08,coat=.45,mottled=.08); v,f=ico(3); H=v*A_([.105,.045,.066])*L; H[:,2]*=1-.20*(v[:,0]>0)*v[:,0]; O=[]
    for k in range(SPH):
        u=np.linspace(0,1,46); x=-.09-u*1.02; z=.115*u**.8*np.sin(2*np.pi*(1.25*u-k/SPH)); P=np.column_stack([x,.25*z,z])*L; rad=np.interp(u,[0,.16,.18,1.],[.026,.022,.014,.005])*L; t=tubedr(P,rad,m,7); V=A_([q.co[:] for q in t.vertices]); F=A_([list(q.vertices) for q in t.polygons]); a=[(tuple(q)) for q in F.tolist()]; g=len(V); a+=[tuple(int(j)+g for j in q) for q in f.tolist()]; _n[0]+=1; O.append(kit.mesh_obj(f'd{_n[0]}',np.vstack([V,H]),a,m,link=False).data)
    _sp[L]=O; return O
def beat(o,me,f,ph=0,v=1.): o.data=me[int((f*v*1.0+ph*SPH))%SPH]
class Egg:   # egg cut open or whole: cell, clear coat (zona), cloud of cells
    def __init__(s,R=.5,seed=1,corona=60,whole=False,zt=.16):
        s.e=empty(); s.R=R; r=R3(seed); cy=F_('eggc',(.98,.80,.56),rough=.4,bump=.18,nscale=5,coat=.3); s.c=inst(ball(cy,5,(R,)*3,b=.015,fr=5),par=s.e); zo=see('zona',(.86,.92,.98),.26,rough=.10,coat=.8); s.z=inst(ball(zo,5,(R*(1+zt),)*3,b=.01),par=s.e); s.z2=inst(ball(see('zon2',(.86,.92,.98),.16,rough=.12,coat=.5),4,(R*1.035,)*3),par=s.e); s.pb=inst(ball(cy,3,(R*.15,R*.13,R*.15)),(-R*.62,-.25*R,R*.86),par=s.e); cm=F_('cum',(.96,.72,.50),bump=.3,coat=.25); me=[ball(cm,3,(R*.15,)*3,b=.10,fr=5,seed=i) for i in range(4)]; s.co=[]; P=[]
        for _ in range(corona*50):
            if len(P)>=corona: break
            d=r.normal(0,1,3); d/=np.linalg.norm(d); q=d*R*(1+zt+.12+r.uniform(0,.38)*(r.uniform()<.6))
            if d[1]<-.45 or any(np.linalg.norm(q-w)<R*.25 for w in P): continue
            P.append(q); s.co.append((inst(me[len(P)%4],q,par=s.e),q))
    def at(s,p,r=None,sc=None): put(s.e,p,r,sc)
