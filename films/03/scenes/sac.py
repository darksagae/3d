# one air sac and its capillary. MODE: flood (0-60 the wall swells, 50-200 the sac fills, blood stays dark), dry (0-160 the same backwards, frame 160 close to normal)
exec(open(ROOT+'/films/39/lib.py').read()); MD=os.environ.get('MODE','flood'); view=std((.3,-11.6,.7),(0,0,-.35)); r=R3(8)
wt=see('fluid',(.96,.46,.34),.30,rough=.08,coat=.9); top=see('ftop',(1.,.66,.54),.62,rough=.08,coat=.8); X_=np.linspace(-1,1,80)
def rad(b): return np.interp(b%(2*np.pi),RIN[0][0],RIN[0][1])*.985
FN,FT=60,70; wf=obj(np.zeros((FN*FT,3)),grid(FN,FT),wt); wp=obj(np.zeros((FT*24,3)),grid(FT,24),top); wb=obj(np.zeros((FN*FT,3)),grid(FN,FT),wt)
def water(h,f):    # h: level from -R0 (empty) to +R0
    z0=-R0*.97; hh=max(h,z0+.02); u=np.linspace(0,1,FN); wv=.025*np.sin(X_[:FT]*0)
    ang=lambda z:np.arctan2(z,np.sqrt(max(1e-6,(R0*.97)**2-z*z)))
    zz=z0+(hh-z0)*u; hw=A_([rad(ang(z))*math.cos(ang(z)) for z in zz]); hl=A_([rad(np.pi-ang(z))*math.cos(ang(z)) for z in zz]); t=np.linspace(0,1,FT); x=-hl[:,None]*(1-t)+hw[:,None]*t; surf=.030*np.sin(x*2.2+2*np.pi*f/40)*u[:,None]**6
    Z=np.repeat(zz[:,None],FT,1)+surf; setv(wf,np.stack([x,np.full_like(x,.04),Z],-1).reshape(-1,3)); s=np.sqrt(np.clip(1-(x/np.where(x>0,hw[:,None],hl[:,None]).clip(1e-3))**2,0,1)); dep=.62*np.sqrt(np.clip(R0**2-Z**2,0,None))
    setv(wb,np.stack([x,.05+s*dep*.94,Z],-1).reshape(-1,3)); k=np.linspace(0,1,24); xs=x[-1]; setv(wp,np.stack([np.repeat(xs[:,None],24,1),.04+(s[-1]*dep[-1])[:,None]*k*.95,np.repeat(Z[-1][:,None],24,1)],-1).reshape(-1,3))
    for o in (wf,wb,wp): o.hide_render=h<=z0+.03
sw=obj(np.zeros((300*8,3)),grid(300,8),see('swell',(.98,.58,.44),.58,rough=.12,coat=.8))   # water in the wall, between capillary and air
dr=ball(see('drop',(.98,.78,.68),.85,rough=.08,coat=.8),3,(.075,)*3); DR=[(inst(dr),r.uniform(0,2*np.pi),r.uniform(),r.uniform(.6,1.5)) for _ in range(46)]
fo=ball(see('foam',(1.,.62,.58),.38,rough=.05,coat=1.),3); FO=[(inst(fo),r.uniform(-1,1),r.uniform(.05,1.),r.uniform(.04,.13),r.uniform(0,6)) for _ in range(130)]
def level(f):
    if MD=='flood': return ss(f,4,64),-R0*.97+3.35*ss(f,50,196)
    return 1-.88*ss(f,60,160),-R0*.97+3.35*(1-ss(f,4,140))
def blood(f,thr):    # a cell turns bright only after it has passed enough open air
    for o,u in U:
        k=(u+f/150.)%1; b=-np.pi*.5-2*np.pi*k; o.data=rb_b if k>thr else rb_d; put(o,(math.cos(b)*RC(b),.02,math.sin(b)*RC(b)),(b*2+u*9,.5*u*6,u*20))
def frame(f):
    q,h=level(f); full=(h+R0*.97)/3.35; leak=(ss(f,16,40) if MD=='flood' else 1-ss(f,0,30)); blood(f,.45+.60*(ss(f,40,120) if MD=='flood' else 1-ss(f,50,140)));
    b=_a; th=.03+.25*q*(1+.18*np.sin(5*b+1)+.12*np.sin(9*b)); ro=RC(b)-.28; tt=np.linspace(0,1,8); R_=ro[:,None]-th[:,None]*tt[None]; setv(sw,np.stack([np.cos(b)[:,None]*R_,-.03-.05*np.sin(np.pi*tt)[None]*np.ones((300,1)),np.sin(b)[:,None]*R_],-1).reshape(-1,3))
    water(h,f); air(f,1-.80*full)
    for i,(o,u,v,rt) in enumerate(AIR):      # air stays above the water
        if not o.hide_render and o.location[2]<h+.12: o.hide_render=True
    for i,(o,u,bb,rt) in enumerate(CC):
        if not o.hide_render and o.location[2]<h+.12: o.hide_render=True
    for i,(o,bb,u,sp) in enumerate(DR):      # drops leave the capillary, cross the wall, run down to the water
        k=(f/46.*sp+u)%1; a_=.35*k; R=RC(bb)-.05-(.32+.26*q)*min(1,k/.55); z=math.sin(bb)*R; x=math.cos(bb)*R; g=max(0,k-.55)/.45; z2=z-1.6*g*g; put(o,(x*(1-.12*g),-.16,z2),s=(.55+.6*min(1,k/.5))*(1-ss(k,.88,1.)),hide=i>leak*len(DR) or z2<h or z2*z2+x*x>(R0+.4)**2)
    for o,x,u,s_,ph in FO:
        a_=max(1e-3,R0*.93*math.sqrt(max(0,1-(min(abs(h),R0*.9)/(R0*.95))**2))); fk=ss(full,.62,1.)*(1 if u<.99 else 0); put(o,(x*a_*.95,-.10-.10*math.sin(ph),h+.02+.34*u*u+.012*math.sin(2*np.pi*f/40+ph)),s=s_*fk+1e-3,hide=fk<=.02)
