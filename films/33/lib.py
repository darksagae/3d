VC=lambda:F_('vco',(.86,.60,.52),bump=.25,nscale=6,coat=.3); GP=lambda:F_('g120',(.30,.42,.74),bump=.25,nscale=9,coat=.35); G4=lambda:F_('g41',(.52,.62,.86),coat=.3); CP=lambda:F_('cap',(.92,.62,.20),bump=.3,nscale=9,coat=.3); RN=lambda:F_('rna',(.72,.16,.34),coat=.35); DN1=lambda:F_('d1',(.16,.34,.66)); RT=lambda:F_('rtm',(.24,.60,.44),bump=.3,nscale=7,coat=.3); IN=lambda:F_('inm',(.66,.34,.70),bump=.3,nscale=7,coat=.3); PR=lambda:F_('prm',(.88,.40,.18),bump=.3,coat=.3)
def spike(): return data(*_sp(),GP())
def _sp():
    v,f=ico(3); P=[(0,0,.0,.05),(0,0,.09,.05),(0,0,.18,.05),(.075,0,.27,.095),(-.04,.066,.27,.095),(-.04,-.066,.27,.095)]; return np.vstack([v*r*(1+.05*nz(v,5,i))[:,None]+A_(p) for i,(*p,r) in enumerate(P)]),np.vstack([f+len(v)*i for i in range(len(P))])
def hivirus(R=1.3,cut=True,par=None,nsp=16,cone=True,mature=True):
    """HIV: fatty coat, spikes, matrix, cone-shaped core with two RNA strands and three enzymes"""
    e=empty(); e.parent=par; v,f=ico(5); W=1+.012*nz(v,6,2); k=v[:,1]>(-.12 if cut else -9); G=f[k[f].all(1)]; inst(data(v*(R*W)[:,None],G,VC()),par=e); parts=dict(e=e)
    if cut: inst(data(v*(R*.90*W)[:,None],G[:,::-1],F_('mtx',(.94,.80,.62),bump=.5,nscale=9)),par=e); a=np.linspace(0,2*np.pi,120); y=-.12*R; r0=R*math.sqrt(1-.0144); inst(tubed(np.column_stack([np.cos(a)*r0*.95,0*a+y,np.sin(a)*r0*.95]),.055*R,VC(),8),par=e)
    s=spike(); i=np.arange(nsp*3)+.5; ph=np.arccos(1-2*i/(nsp*3)); th=np.pi*(1+5**.5)*i; D=np.column_stack([np.cos(th)*np.sin(ph),np.sin(th)*np.sin(ph),np.cos(ph)]); parts['sp']=[]
    for d in D:
        if cut and d[1]<-.05: continue
        o=inst(s,d*R*1.0,par=e,s=R*.95); o.rotation_euler=Vector(d).to_track_quat('Z','Y').to_euler(); parts['sp'].append(o)
    if cone:
        c=empty(); c.parent=e; parts['cone']=c; t=np.linspace(-1,1,40); rad=(.20+.15*(t+1)/1*.95)*R*np.sqrt(np.clip(1-np.abs(t)**10,.02,1)); P=np.column_stack([0*t,0*t,t*.62*R]); T=np.linspace(0,np.pi,40); V=np.stack([rad[:,None]*np.cos(T)[None],rad[:,None]*np.sin(T)[None],np.repeat(P[:,2:],40,1)],-1); V=V*(1+.03*np.sign(np.sin(T*9)[None]*np.sin(t*22)[:,None]))[:,:,None]; inst(data(V.reshape(-1,3),grid(40,40),CP()),par=c); inst(tubed(np.column_stack([np.r_[rad,-rad[::-1]],0*np.r_[t,t]-.01,np.r_[t,t[::-1]]*.62*R]),.030*R,CP(),8),par=c)
        for s_ in (-1,1): u=np.linspace(0,1,90); inst(tubed(np.column_stack([s_*.09*R+.10*R*np.sin(u*26+s_)*(.5+u*.7),-.03+.03*np.cos(u*31),(-.5+u*1.0)*R]),.022*R,RN(),7),par=c)
        for m,x,z,q in ((RT(),.02,.30,1),(RT(),-.10,-.12,2),(IN(),.13,.08,3),(PR(),-.02,.46,4)): inst(blob(m,6,.13*R,q),(x*R,-.10*R,z*R),par=c)
    return parts
def cd4(): return beads([[0,0,-.5],[0,0,-.2],[0,0,.08],[.03,0,.30],[.07,0,.52],[.10,0,.72]],[.10,.09,.10,.12,.12,.12],F_('cd4',(.16,.50,.46),bump=.25,coat=.35))
def ccr5(): return beads([[.15*math.cos(a),.15*math.sin(a),z] for a in np.arange(7)*2*np.pi/7 for z in (-.42,-.2,.02,.16)],.085,F_('ccr',(.88,.52,.20),bump=.2,coat=.35))
Tcell=lambda R=1.5,seed=2,**k:lymphocyte(R,seed,gran=((F_('mit',(.60,.22,.18)),10,.03,.05),),**k)
