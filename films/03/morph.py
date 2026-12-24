# shape changes of the real heart: dil = stretched and thin-walled, hyp = thick wall and small cavity, w = strength of the beat
MK=dict(dil=0.,hyp=0.,w=1.,n=1.)
def morph(P):
    q=P-LVB; h=q@lax; u=h/LL; r=q-np.outer(h,lax); rr=np.linalg.norm(r,axis=1)+1e-6; er=r/rr[:,None]
    w=sm((u+.16)/.34)*(1-.25*sm((u-.95)/.25)); side=er@ts; rv=sm((side-.05)/.6)
    inner=1-sm((rr-15)/21); grow=np.minimum(rr,46)*(.36*inner+.27)*(1-.55*rv)
    D_=er*(grow*w)[:,None]+lax*(3.*sm(u))[:,None]*1.
    wa=sm((-h+2)/14)*(1-sm((-h-34)/18))
    for c_,k in ((la,.26),(ra,.13)): d=P-c_; dd=np.linalg.norm(d,axis=1); D_+=d*(k*np.exp(-(dd/36)**4)*wa)[:,None]
    H_=er*((-.42*rr*inner+3.2*sm((rr-20)/12))*w*(1-.85*rv)*(1-.8*sm((u-.72)/.26)))[:,None]
    for c_,k in ((la,.18),): d=P-c_; dd=np.linalg.norm(d,axis=1); H_+=d*(k*np.exp(-(dd/36)**4)*wa)[:,None]
    return D_,H_
_MC={}
def beat(ph):
    v,a=timing(ph); av,sl=openings(ph); w=MK['w']
    for o,P,V,A,*cl in list(VAL)+list(MOV):
        if o.name not in _MC: _MC[o.name]=morph(P)
        d,h=_MC[o.name]; Q=P+MK['dil']*d+MK['hyp']*h+w*v*V+a*A
        if cl: Q=Q+(1-av)*cl[0]
        o.data.vertices.foreach_set('co',(Q*S).astype(np.float32).ravel()); o.data.update()
    for fn in CALL: fn(ph,v,a,av,sl)
