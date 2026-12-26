# a newborn, see-through: the liver should clear the ammonia (violet). It does not; the poison spreads and reaches the brain; he moves less and breathes faster. 0..240
exec(open(HERE+'/lib.py').read()); r=R3(4); view=std((.0,-14.2,2.9),(0,0,.15),lens=44,fs=30,bg=(.030,.016,.018))
def bodyfn(P):
    S=smin; Q=np.abs(P*[1,0,0])+P*[0,1,1]; d=_ell(P,(0,.05,2.62),(.88,.95,.98)); d=S(d,_ell(Q,(.34,-.58,2.18),(.34,.32,.32)),.22); d=S(d,_ell(P,(0,-.58,1.86),(.30,.26,.22)),.2); d=S(d,_ell(P,(0,-.96,2.32),(.10,.13,.085)),.10); d=S(d,_ell(P,(0,-.88,2.03),(.17,.09,.05)),.05); d=np.maximum(d,-_ell(P,(0,-1.0,2.035),(.13,.10,.012))); d=S(d,_ell(Q,(.88,.08,2.42),(.07,.17,.24)),.06); d=S(d,_ell(Q,(.33,-.80,2.47),(.17,.09,.075)),.05)
    d=S(d,_cap(P,(0,.05,1.95),(0,.05,1.35),.40,.46),.22); d=S(d,_ell(P,(0,.05,.72),(.88,.62,.88)),.3); d=S(d,_ell(P,(0,-.10,.02),(.86,.72,.80)),.3)
    d=S(d,_cap(Q,(.70,.05,1.18),(1.50,-.05,1.10),.27,.235),.18); d=S(d,_cap(Q,(1.52,-.05,1.12),(1.62,-.35,1.86),.225,.165),.09); d=S(d,_ell(Q,(1.62,-.42,2.10),(.19,.17,.21)),.08)
    d=S(d,_cap(Q,(.42,.05,-.52),(1.26,-.55,-1.02),.40,.31),.22); d=S(d,_cap(Q,(1.26,-.55,-1.02),(.82,-.40,-1.95),.29,.20),.12); d=S(d,_ell(Q,(.74,-.62,-2.18),(.17,.34,.15)),.10); return d
V0,F0=sdfmesh(bodyfn,[-2.2,-1.35,-2.6],[2.2,1.2,3.9],.042); sk=vmat('bsk',rough=.45,bump=.15,ns=9,coat=.15,mott=.05); SKA=sk.node_tree.nodes['Principled BSDF'].inputs['Alpha']; SKA.default_value=.36; c=np.tile(A_([.42,.215,.13]),(len(V0),1))*(1+.05*nz(V0,4,3))[:,None]
hr=(V0[:,2]>2.95+.25*V0[:,1]*-1*0)&(V0[:,2]-2.75+.55*(-V0[:,1])*-1.*0>0)&(V0[:,2]>3.05-.45*np.clip(V0[:,1],-.4,1)); c[hr]=c[hr]*.30; np_=(np.hypot(V0[:,0]*.9,0)<.98)&(V0[:,2]<-.12)&(V0[:,2]>-.80-.25*np.abs(V0[:,0]))&(np.abs(V0[:,0])<.86); c[np_]=A_([.86,.88,.90]); BD=cmesh('baby',V0,F0,c,sk)
lid=F_('lid',(.10,.04,.03),coat=.2); a=np.linspace(-1,1,20); EY=[inst(tubed(np.column_stack([g*.33+.15*a,-.905+.03*a**2,2.45-.035*(1-a**2)]),.013,lid,6)) for g in (-1,1)]
L_=organ('gut')['liv']; v=(L_[0]-L_[0].mean(0))*A_([1,1,1])/128.; LV=cmesh('liv',v+A_([-.06,-.02,.42]),L_[1],np.tile(A_([.46,.09,.06]),(len(v),1))*(1+.1*nz(v,4,2))[:,None],vmat('lvm',rough=.4,bump=.15,ns=6,coat=.4)); B=organ('brain'); BR=[]; bm=vmat('brm',rough=.42,bump=.1,ns=6,coat=.35,mott=.08)
for k in B:
    if 'ven' in k: continue
    q=A_(B[k][0],float)/100.*.92; cb=mix((.84,.58,.52),(.80,.46,.42),np.clip(.5+.4*nz(q,3,3),0,1)); BR.append((cmesh('b'+k,q+A_([0,.08,2.76]),B[k][1],cb,bm),q,cb))
cl=vmat('cloth',rough=.85,bump=.35,ns=14,coat=0,mott=.05); X,Z=np.meshgrid(np.linspace(-6,6,160),np.linspace(-10,9,220),indexing='ij'); Y=1.0+.10*np.sin(X*1.3+.8*Z)+.07*np.sin(2.6*X-1.1*Z)+.05*np.sin(4*Z)-.35*np.exp(-((X/1.9)**2+((Z-.6)/3.0)**2)*-1*0); cmesh('cloth',np.stack([X,Y,Z],-1).reshape(-1,3),grid(160,220)[:,::-1],np.tile(A_([.30,.44,.50]),(X.size,1))*(1+.05*np.sin(Z*9).ravel())[:,None],cl)
nh=beads([[0,0,0],[.07,0,.05],[-.07,0,.05],[0,0,-.085]],[.062,.036,.036,.036],glow('nh',(.55,.22,1.),1.5),l=2); AM=[]
for i in range(120): z0=r.uniform(-1.9,1.2); s=1 if r.uniform()<.5 else -1; p=A_([r.uniform(-.55,.55),-.25,r.uniform(-.4,.6)]) if i%3 else A_([s*r.uniform(.6,1.15),-.45,r.uniform(-1.5,-.6)]); q=r.normal(0,1,3); q/=np.linalg.norm(q); AM.append((inst(nh),p,A_([.62*q[0],-.05-.42*abs(q[1]),2.76+.62*q[2]]),r.uniform(),r.uniform(0,6,3)))
def frame(f):
    act=1-ss(f,50,120); fr=np.sum([.20+.38*ss(q,70,130) for q in range(int(f))]); am=.035+.035*ss(f,70,130); br=.5-.5*math.cos(fr); V=V0.copy(); ch=np.exp(-((V[:,2]-.75)/.55)**2)*(np.abs(V[:,0])<1.0); V[:,1]-=am*2.2*br*ch*np.clip(-V[:,1]+.2,0,1); V[:,0]*=1+am*br*ch
    for g in (-1,1):   # arms and legs kick, then lie still
        w=sm((V[:,0]*g-.80)/.5)*sm((V[:,2]-.55)/.4)*(V[:,2]<2.6)*(np.hypot(V[:,0],V[:,2]-2.6)>1.0); a=(.16*math.sin(f*.21+g)*act+.42*(1-act)); x,z=V[:,0]-g*.72,V[:,2]-1.15; c_,s_=np.cos(-g*a*w*-1*-1),np.sin(-g*a*w*-1*-1); V[:,0],V[:,2]=x*c_-z*s_+g*.72,x*s_+z*c_+1.15
        w=sm((-V[:,2]-.55)/.5)*(V[:,0]*g>.05); a=.10*math.sin(f*.26+2*g)*act; x,z=V[:,0]-g*.4,V[:,2]+.5; V[:,0],V[:,2]=x*np.cos(a*w)-z*np.sin(a*w)+g*.4,x*np.sin(a*w)+z*np.cos(a*w)-.5
    setv(BD,V); sw=ss(f,150,236); LV.location=(0,-.02*br,0)
    for o,q,cb in BR: setv(o,q*(1+.055*sw)+A_([0,.08,2.76])); setc(o,np.clip(paint(cb*(1.),sw*.42,(.62,.30,.52)),0,1)); o.data.update()
    for i,(o,p,q,u,ph) in enumerate(AM):
        b=ss(f,14+130*u,30+130*u); go=ss(f,44+120*u,104+120*u); m=A_([.12*math.sin(ph[0]),-.35,1.55]); w=p+(m-p)*ss(go,0,.55)+(q-m)*ss(go,.45,1.); put(o,w+.04*np.sin(f*.07+ph),ph+f*.02,s=b*(.85+.2*math.sin(f*.1+ph[1]))+1e-3,hide=b<=0)
