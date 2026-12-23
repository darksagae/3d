# osteoclast digs a pit with acid (0-110), leaves; osteoblasts line the pit, lay osteoid, it hardens (110-240). DRUG=1: bisphosphonate in the bone kills the osteoclast (0-140)
exec(open(HERE+'/lib.py').read()); DR=bool(os.environ.get('DRUG')); LS=[None]; oc=oclast(); OB=[oblast(.60,i+2) for i in range(6)]; ac=ball(F_('hpl',(.98,.86,.14),rough=.3,coat=.4,mottled=.05),2,(.05,)*3); ca=ball(F_('ca',(.93,.93,.90),rough=.3,coat=.4),2,(.06,)*3); r=R3(5); AC=[(inst(ac),r.uniform(-1.6,1.6),r.uniform(),r.uniform(-1.7,-1.35)) for _ in range(60)]; CA=[(inst(ca),r.uniform(-1.6,1.6),r.uniform(),r.normal(0,1,3)) for _ in range(46)]; bs=blob(glow('bis',(.86,.12,.34),.3),4,.10,2); BS=[(inst(bs),r.uniform(-3,3),r.uniform(-1.6,-1.35),r.uniform(),r.uniform(0,6,3)) for _ in range(46)] if DR else []
RF=[(inst(tubed([[0,0,0],[.03,0,-.16],[-.02,0,-.34]],.045,F_('ocl'),7)),x) for x in np.linspace(-1.5,1.5,24)]; view=std((.6,-12.4,2.0),(.1,0,-.6))
def pit(f): return 1.35*ss(f,14,105)*(1-(0 if DR else ss(f,150,236))) if not DR else .50*ss(f,14,60)
def top(x,y,f): p=pit(f); X_=x-(.0); return -.10+.05*np.sin(x*1.7)+.04*np.sin(y*2+x)-p*np.exp(-np.abs(X_/1.75)**3.2-np.abs((y+1.3)/2.2)**3)
def frame(f):
    if LS[0]: [bpy.data.objects.remove(o) for o in LS[0]]
    P0=1.35; ost=0 if DR else ss(f,150,236)
    def cx(c,x,z,d):
        if ost>0: old=-.10-P0*np.exp(-np.abs(x/1.75)**3.2); new=z>old; c=paint(c,new*(1-.75*ss(f,215,240)),(.94,.56,.46)); 
        return c
    LS[0]=bone(lambda x,y:top(x,y,f),colx=cx); lv=0 if DR else ss(f,112,140); z=-pit(f)+1.02; die=ss(f,84,136) if DR else 0
    oc.at((.12*math.sin(f*.08)+5.6*lv,-.55,z+3.6*lv*(1-.4*lv)),sc=1-.42*die); oc.deform(lambda V:V*(1+.05*np.sin(V[:,:1]*5+f*.15))*(1+die*.22*nz(V,5,4)[:,None]))
    for g in oc.G: g[0].hide_render=die>.6
    for o,q in oc.nuc: setv(o,(q-q.mean(0))*(1-.55*die)+q.mean(0))
    for o,x in RF: on=(lv<=0) and die<.35; put(o,(x+.12*math.sin(f*.08),-1.42,-pit(f)*math.exp(-abs(x/1.75)**3.2)+.36+.05*math.sin(f*.4+x*5)),hide=not on)
    for o,x,u,y in AC: k=(f/28.+u)%1; put(o,(x,y,-pit(f)*math.exp(-abs(x/1.75)**3.2)+.40-.38*k),hide=lv>0 or die>.35 or f<8)
    for o,x,u,v in CA: k=(f/60.+u)%1; b0=-pit(f)*math.exp(-abs(x/1.75)**3.2); put(o,(x+(1.9 if x>0 else -1.9)*k+.2*v[0]*k,-1.6,b0+.1+2.9*k*k),hide=lv>0 or die>.35 or f<14)
    for i,c in enumerate(OB): x=-1.55+i*.62; u=ss(f,118+i*5,150+i*5); h=top(A_([x]),A_([-1.3]),f)[0]; c.at((x*u+(-6.5)*(1-u),-.80,h+.60+2.2*(1-u)+.03*math.sin(f*.12+i))); hide(c.e,DR or u<=0)
    for o,x,y,u,rt in BS: a=ss(f,20*u,30+20*u); zz=float(top(A_([x]),A_([-1.3]),f)[0]); eat=ss(f,58+20*u,84+20*u) if abs(x)<1.5 else 0; put(o,A_([x,y-.08,4.*(1-a)+(zz-.10)*a])*(1-eat)+A_([x*.8,-1.62,zz+.9+u*.8])*eat,rt)
