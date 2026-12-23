# new viruses push out through the membrane, pinch off, and the cone forms. 0..200. DRUG=1: protease blocked, no cone
exec(open(HERE+'/lib.py').read()); DR=bool(os.environ.get('DRUG')); M_=Mem(x=(-5.4,5.5),h=.155,r=.080,col=(.46,.56,.72)); r=R3(7); S=[(-1.75,0),(1.55,36)]; sp=spike(); im=ball(F_('gag',(.93,.70,.30),coat=.3),2,(.07,.07,.13)); OB=[]
for x0,t0 in S:
    i=np.arange(46)+.5; ph=np.arccos(1-2*i/46); th=np.pi*(1+5**.5)*i; D=np.column_stack([np.cos(th)*np.sin(ph),np.sin(th)*np.sin(ph),np.cos(ph)]); G=[(inst(im),d) for d in D if d[1]>-.2]; j=np.arange(120)+.5; ph=np.arccos(1-2*j/120); th=np.pi*(1+5**.5)*j; D2=np.column_stack([np.cos(th)*np.sin(ph),np.sin(th)*np.sin(ph),np.cos(ph)]); G+=[(inst(im),d) for d in D2 if d[1]>-.2]; V=hivirus(1.0,nsp=15); rn=empty(); [inst(tubed(np.column_stack([.22*np.sin(u*15+k),-.05+0*u,(u-.5)*.75]),.026,RN(),7),par=rn) for k in (0,2) for u in (np.linspace(0,1,60),)]; OB.append((x0,t0,G,V,rn))
SPK=[(inst(sp),x,y) for x,y in ((-3.6,-.9),(-.2,-1.1),(3.4,-.8),(0.,1.),(-2.9,1.6),(3.1,1.9),(4.4,-.2))]; rb=Drift(6,(-8,8),(4,9),(2.4,7),1.7,.06,3); view=std((.6,-12.8,2.2),(0,0,.8))
def frame(f):
    rb.go(f); H=[]
    for x0,t0,G,V,rn in OB:
        a=ss(f-t0,8,78); p=ss(f-t0,78,96); up=ss(f-t0,94,168); cz=-.95+2.05*a+.35*p+1.9*up; H.append((x0,a,p,cz)); fr=p>=.98
        put(V['e'],(x0,-1.05,cz),(0,.35*math.sin(up*3),0)); hide(V['e'],a<.35); 
        for o in V['sp']: o.hide_render=a<.35 or (o.location.z<-.15 and p<.9)
        for q in V['e'].children:
            if q.type=='MESH' and q not in V['sp']: q.scale=(1,)*3; q.hide_render=a<.55 
        m=0 if DR else ss(f-t0,112,150); hide(V['cone'],m<=.02); V['cone'].scale=(max(m,.01),)*3; put(rn,(x0,-1.18,cz),(0,.2,0)); hide(rn,m>.5)
        for o,d in G: R=.80; s=ss(f-t0,0,46); put(o,A_([x0,-1.0,cz])+d*R*A_([1,.9,1]) if s>=1 else (A_([x0,-1.0,cz])+d*R)*s+A_([x0+d[0]*2.4,-.9+d[1],-3.4+d[2]*1.4])*(1-s),Vector(d).to_track_quat('Z','Y').to_euler(),s=max(1-m,.01),hide=m>.95)
    def zf(x,y):
        z=0*x; 
        for x0,a,p,cz in H: q=np.sqrt((x-x0)**2+((y+1.05))**2); hN=1.12; b=np.where(q<1.10,np.sqrt(np.maximum(0,1.10**2-q**2)),0); z=z+(np.where(q<1.10,np.minimum(b+max(cz,-.9),9)*(cz>-.95),0)*(1-p)*(a>0)).clip(0)*(a<.98)+.45*a*(1-p)*np.exp(-((q-1.2)/.35)**2)
        return z,np.zeros((len(x),2))
    def hd(x,y,q):
        h=np.zeros(len(x),bool)
        for x0,a,p,cz in H: h|=(np.sqrt((x-x0)**2+(y+1.05)**2)<1.02)&(a>.35)&(p<.6)
        return h
    M_.go(zf,hd)
    for o,x,y in SPK: put(o,(x,y,0),s=1.)
