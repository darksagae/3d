# shape changes of the real heart, each with its own strength in MK: dil stretched, hyp thick wall, la / ra big atria, sep thick septum. w = strength of the beat, fe = where the blood stream ends
MK=dict(dil=0.,hyp=0.,la=0.,ra=0.,sep=0.,w=1.,n=1.,fe=.98); MV_=dict(lo=0.,hi=1.,sam=0.,tk=0.,tlo=0.); RADS={}
def morph(P):
    q=P-LVB; h=q@lax; u=h/LL; r=q-np.outer(h,lax); rr=np.linalg.norm(r,axis=1)+1e-6; er=r/rr[:,None]
    w=sm((u+.16)/.34)*(1-.25*sm((u-.95)/.25)); side=er@ts; rv=sm((side-.05)/.6)
    inner=1-sm((rr-15)/21); grow=np.minimum(rr,46)*(.36*inner+.27)*(1-.55*rv)
    out={'dil':er*(grow*w)[:,None]+lax*(3.*sm(u))[:,None],'hyp':er*((-.42*rr*inner+3.2*sm((rr-20)/12))*w*(1-.85*rv)*(1-.8*sm((u-.72)/.26)))[:,None]}
    wa=sm((-h+2)/14)*(1-sm((-h-34)/18))
    for n_,c_,k,R in (('la',la,.62,38),('ra',ra,.52,37)): d=P-c_; dd=np.linalg.norm(d,axis=1); out[n_]=d*(k*np.exp(-(dd/R)**4)*wa)[:,None]
    win=sm((u-.02)/.16)*(1-sm((u-.62)/.26)); sp=sm((side-.15)/.45); out['sep']=er*((-.62*np.minimum(rr,17)*(1-sm((rr-15)/13))+5.*sm((rr-15)/11)*(1-sm((rr-34)/14)))*win*sp)[:,None]
    return out
def mtot(d): return sum(MK[k]*v for k,v in d.items() if MK[k])
_MC={}
def beat(ph):
    v,a=timing(ph); av,sl=openings(ph); w=MK['w']
    for o,P,V,A,*cl in list(VAL)+list(MOV):
        if o.name not in _MC:
            _MC[o.name]=morph(P)
            if cl:      # leaflets: normal direction, used to thicken them
                n=np.empty(len(P)*3,np.float32); o.data.vertices.foreach_get('normal',n); c_=mv if '7235' in o.name else tv; d=(P-c_)@AX; d=d-np.percentile(d,3); _MC[o.name+'n']=n.reshape(-1,3)*(1-sm((d-9)/7))[:,None]; _MC[o.name+'b']=sm(d/11)*(1-sm((d-14)/12))
        Q=P+mtot(_MC[o.name])+w*v*V+a*A
        if cl:
            m_='7235' in o.name; av_=MV_['lo']+(MV_['hi']-MV_['lo'])*av if m_ else MV_['tlo']+(1-MV_['tlo'])*av; Q=Q+(1-av_)*cl[0]
            if m_: Q=Q+_MC[o.name+'n']*MV_['tk']+ts*(MV_['sam']*v*_MC[o.name+'b'])[:,None]
        o.data.vertices.foreach_set('co',(Q*S).astype(np.float32).ravel()); o.data.update()
    for fn in CALL: fn(ph,v,a,av,sl)
