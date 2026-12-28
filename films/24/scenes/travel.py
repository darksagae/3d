# tumour cells in the blood: one is torn apart, one is killed by a natural killer cell, one hides in platelets, sticks to the wall and squeezes out. 0..240
r=R3(7); view=std((.7,-13.4,1.4),(0,0,.15),fs=2.); collagen(120,(-8,8),(1.8,5),(-6.6,6.6),4); TV=Tube(x=(-8,8),z=-.75,y=0,n=34,Rc=.30,sp=2.2,q=.86,wall=.16,seed=2); R0=1.95
tm=dict(mem=F_('tm',(.46,.26,.48),bump=.45,nscale=5),cyt=F_('tc',(.68,.46,.64),rough=.55,coat=.1),nucm=F_('tn',(.24,.06,.28),bump=.4,nscale=5,mottled=.4)); T=[Cell(.66,3+i,nuc=((.05,0,.54,.50,i),),l=5 if i==2 else 4,rough=.08,**tm) for i in range(3)]
NK=Cell(.60,31,mem=F_('nk',(.30,.50,.46),bump=.35),cyt=F_('nkc',(.48,.70,.66),rough=.55),nuc=((-.12,.05,.50,.52,0),),nucm=F_('nkn',(.20,.14,.36),bump=.4),gran=((F_('nkg',(.86,.26,.22),coat=.4),16,.05,.08),),l=5)
fr=[(inst(ball(tm['mem'],3,b=.25,fr=3,seed=i)),r.normal(0,1,3),r.uniform(.09,.22),k) for k in (0,1) for i in range(16)]; gz=[(inst(ball(glow('gz',(1.,.36,.20),1.2),2)),r.uniform(-.25,.25),r.uniform()) for _ in range(16)]
v,f_=ico(3); pk=nz(v,5,8); sp=data(v*(.85+.75*np.clip(pk-.75,0,None))[:,None],f_,F_('plt2',(.94,.82,.60),bump=.35)); PL=[]
for i in range(40): z_=1-2*(i+.5)/40; a=i*2.39996; q=math.sqrt(1-z_*z_); d=A_([q*math.cos(a),z_*.8,q*math.sin(a)]); PL.append((inst(sp),d/np.linalg.norm(d),r.uniform(0,6,3),r.uniform(),r.uniform(-1.4,1.4)))
nu=ball(F_('nue',(.36,.13,.30),bump=.3),3,(.30,.13,.12)); EN=[inst(nu,(x,-.05,-.75+s*(R0+.10))) for x,s in ((-3.,1),(-1.35,1),(3.2,1),(-2.3,-1),(.2,-1),(2.6,-1))]; XE=.95; rim=[Cell(.0001+.34,50+i,mem=F_('ti',(.80,.30,.24)),nuc=(),l=3) for i in range(0)]
drift=lambda f,x0,v:x0+v*f
D=[Cell(.50,60+i,nuc=((.05,0,.54,.50,i),),l=4,rough=.08,**tm) for i in range(3)]
def frame(f):
    # the wall bulges and parts where the cell leaves
    ex=ss(f,146,206); w=ss(f,150,172)*(1-ss(f,196,216)); TV.set(lambda x:R0+.03*np.sin(x*1.2)+0*x,f,T=17)
    if w>0:
        for o in (TV.i,TV.o,TV.r[0],TV.r[1]): V=np.empty(len(o.data.vertices)*3,np.float32); o.data.vertices.foreach_get('co',V); V=V.reshape(-1,3); top=np.clip((V[:,2]+.75)/R0,0,1)**3*np.exp(-np.clip(V[:,1]-.2,0,9)/.8); d=V[:,0]-XE; ad=np.abs(d); V[:,0]=XE+np.where(d>=0,1,-1)*np.where(ad<1.6,ad+(.50*w*top)*(1-ad/1.6),ad); setv(o,V)
    # 1: torn by the current
    x=-4.6+f*.105; b=ss(f,44,66); p=A_([x,-.35,-1.85+.12*math.sin(f*.1)]); st=1+.55*ss(f,16,46); T[0].at(p,(0,.25*math.sin(f*.08),0)); T[0].e.scale=(st*(1-b)+1e-3,(1-b)/st**.5+1e-3,(1-b)/st**.5+1e-3); hide(T[0].e,b>=.98)
    # 2: found by the natural killer cell
    x2=-6.6+.105*min(f,62)+.03*max(0,f-62); q=A_([x2,-.45,.15+.10*math.sin(f*.09)]); nk=q+A_([1.16,.0,.10])+A_([4.2,-.1,.8])*(1-ss(f,20,62))+A_([4.4,0,-.3])*ss(f,122,176); NK.at(nk,(0,.3*math.sin(f*.06),0)); b2=ss(f,96,120); T[1].at(q,(0,.2*math.sin(f*.07),0),sc=max(1e-3,(1-.25*ss(f,82,100))*(1-b2))); hide(T[1].e,b2>=.98)
    for o,y,u in gz: t0=64+20*u; k=(f-t0)/14.; put(o,nk+(q-nk)*(.35+.42*min(max(k,0),1))+A_([0,-.42,y]),s=.055*(1-ss(f,t0+14,t0+24))+1e-3,hide=k<0 or f>t0+24)
    for o,d,s,k in fr:
        c,b_,t0,vx=(p,b,44,.105) if k==0 else (q,b2,96,.05); d_=d/np.linalg.norm(d); g=ss(f,t0,t0+40); put(o,c+d_*A_([.9,.35,.7])*(.25+.75*g)+A_([vx*0*(f-t0),0,0]),d*3+f*.05,s=max(1e-3,s*b_*(1-ss(f,t0+34,t0+78))),hide=b_<=0 or f>=t0+78)
    # 3: in its coat of platelets, rolls, sticks, squeezes out and settles
    a=ss(f,30,112); X3=-6.2+7.15*a; z=-.55+1.13*ss(f,76,118)+ex*2.85; c=A_([X3,-.42,z]); thin=math.sin(np.pi*ss(f,150,200)); T[2].at(c,(0,-2.2*a,0) if ex<=0 else (0,-2.2,0)); 
    rs=(1-.40*thin,1.,1+.55*thin); T[2].e.rotation_euler=(0,-2.2*a*(1-ss(f,140,150)),0); T[2].e.scale=rs; dv=ss(f,210,240); T[2].e.location.x-=.0; 
    for i,(o,d,rt,u,h) in enumerate(PL):
        come=ss(f,34+36*u,58+36*u); off=ss(f,146+22*u,176+22*u); ca,sa=math.cos(-2.2*a),math.sin(-2.2*a); d2=A_([d[0]*ca+d[2]*sa,d[1],-d[0]*sa+d[2]*ca]); base=A_([X3,-.42,min(z,.58)])+d2*.80; far=A_([X3-1.2-2.5*u,-.3,-.75+h]); lp=base+(far-base)*(1-come)+A_([5.5*off**1.5,0,-.5*off]); put(o,lp,rt+f*.03*(1-come),s=.17,hide=lp[0]>5.5)
    for i,cc in enumerate(D):
        u=ss(f,206+8*i,226+7*i); an=(.5,2.5,1.6)[i]; cc.at(c+A_([.80*math.cos(an)*u,.05*i,.62*math.sin(an)*u]),(0,i,0),sc=max(1e-3,u*.95)); hide(cc.e,u<=.02)
