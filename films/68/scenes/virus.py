# a cell cut open. MODE=fl: yellow fever virus is taken in (0-74), the bubble turns acid and the spikes stand up (74-112), the thread slips out (112-150), copies, new viruses leave (160-239)
# MODE=ade: dengue virus with old antibodies; hooks of the macrophage catch the antibodies and pull virus after virus in; alarm signals pour out
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','fl'); r=R3(7); nx_,nz2=380,620; xs=np.linspace(-4.2,4.2,nx_); zs=np.linspace(-7.4,5.9,nz2); X,Z=np.meshgrid(xs,zs,indexing='ij'); P2=np.column_stack([X.ravel(),Z.ravel()]); x_,z_=P2.T
SF=lambda x:2.25+.10*np.sin(np.asarray(x)*1.3+1)+(.16*np.sin(np.asarray(x)*2.9) if MD=='ade' else 0)
CB=(.80,.55,.56) if MD=='fl' else (.72,.54,.70); C0=np.tile(A_(CB),(len(P2),1))*(1+.05*nz(P2,2.,3)+.05*nz(P2,8,4))[:,None]
# folded inner membranes, nucleus, mitochondria: painted
er=np.exp(-((x_+.5)/2.5)**4-((z_+3.0)/1.55)**4); w=np.sin((z_+.22*np.sin(x_*1.7)+.12*nz(P2,1.3,8))*15); C0=paint(C0,sm((er-.35)/.2)*sm((w-.35)/.3),(.58,.26,.36)); Y0=-1.0-.07*sm((er-.35)/.2)*sm((w-.2)/.5)
nd=np.hypot((x_-2.5)/1.75,(z_+5.9)/1.9)*(1+.02*nz(P2,2,5)); C0=paint(C0,1-sm((nd-1)/.03),(.36,.15,.36)); C0=paint(C0,(1-sm((nd-.94)/.03)),mix((.42,.18,.42),(.60,.32,.56),np.clip(.5+.4*nz(P2,5,6),0,1))); Y0=Y0-.25*np.sqrt(np.clip(1-nd**2,0,1))
for k,(a,b,g) in enumerate(((2.5,.3,.5),(-2.7,.4,-.4),(2.3,-1.9,1.1),(-2.9,-5.6,.3),(.2,-5.7,-.2))):
    c,s=math.cos(g),math.sin(g); u=((x_-a)*c+(z_-b)*s)/.62; v=(-(x_-a)*s+(z_-b)*c)/.30; q=np.sqrt(u**2+v**2); C0=paint(C0,1-sm((q-1)/.06),(.70,.30,.16)); C0=paint(C0,(1-sm((q-.86)/.06))*sm((np.sin(u*17+2*np.sign(v))+.1)/.4),(.92,.62,.36)); Y0=Y0-.18*np.sqrt(np.clip(1-q**2,0,1))
FC=cmesh('cy',np.column_stack([x_,Y0,z_]),grid(nx_,nz2),C0,vmat('cym',rough=.42,bump=.16,ns=9,coat=.35,mott=.05))
rb_=ball(F_('ribo',(.30,.32,.52),coat=.3),2,b=.1); 
for _ in range(210): a,b=r.normal(-.5,1.15),r.normal(-3.0,.75); inst(rb_,(np.clip(a,-3,2.2),-1.12,np.clip(b,-4.5,-1.6)),s=.045)
COL=((.80,.64,.34),(.54,.32,.20)) if MD=='fl' else ((.42,.62,.60),(.20,.34,.42)); ST=[flavi_me(.44,COL,spike=k/6) for k in range(7)]
EV=[(-.45,0,.45)] if MD=='fl' else [(-.95,0,.25),(1.35,30,-.35)]; BR=.70
VR=[inst(ST[0]) for _ in EV]; TH=[inst(ST[0]) for _ in EV]; rm=F_('rna',(.16,.66,.58),rough=.3,coat=.6)
SM=[flavi_me(.15,COL,seed=k) for k in range(3)]; bub=see('bub',(.95,.80,.70),.22,rough=.05,coat=1.); bb=ball(bub,3); N=120; NV=[(inst(SM[k%3]),inst(bb),r.uniform(),r.normal(0,1,3),r.uniform(-2.5,2.5)) for k in range(N)]
CP=[]
for k in range(26): t=np.linspace(0,1,40); L=r.uniform(.35,.6); q=r.uniform(0,6); P=np.column_stack([L*(t-.5)*2,.03*np.sin(t*9),.09*np.sin(t*11+q)+.10*np.cos(t*6+q)]); CP.append((inst(tubedr(P,np.full(40,.026),rm,7)),A_([np.clip(r.normal(-.5,1.2),-2.6,2.2),-1.24,r.uniform(-4.6,-1.3)]),r.uniform(0,6),r.uniform()))
hp=ball(glow('hpl',(1.,.62,.20),1.6),2); HP=[(inst(hp),r.uniform(),r.normal(0,1,3),k%len(EV)) for k in range(46)]
if MD=='ade':
    ABM=ab_me((.36,.56,.92),1.5); AB=[(inst(ABM),e,2*np.pi*(k+.3)/7,r.uniform(),r.normal(0,1,3)) for e in range(2) for k in range(7)]; FA=[(inst(ABM),r.uniform(-2.6,2.6),r.uniform(3.1,5.4),r.uniform(0,6)) for _ in range(9)]
    hk=F_('fcr',(.95,.70,.22),coat=.4); hkm=beads([(0,0,.03),(0,0,.12),(-.07,0,.21),(.07,0,.21)],(.05,.05,.055,.055),hk); HK=[(inst(hkm),x) for x in np.linspace(-3.4,3.4,24)]
    sg=ball(glow('sig',(.98,.35,.62),1.5),2,b=.1); SG=[(inst(sg),r.uniform(),r.uniform(-2.8,2.8),r.normal(0,1,3)) for _ in range(120)]
view=std((1.4,-13.8,1.6),(0,0,-.75),fs=5,lens=44,bg=(.045,.016,.022))
def ev(k,f):   # place of the bubble, its radius, place of the virus
    x,t0,dr=EV[k]; g=f-t0; s=float(SF(x)); u=ss(g,38,72); c=A_([x+dr*ss(g,70,110),s+.75-2.45*u]); R=BR*ss(g,34,48)*(1-ss(g,150,186)); p=A_([x,5.9-(5.9-s-.52)*ss(g,0,36)]); p=p*(1-ss(g,34,50))+A_([c[0],c[1]])*ss(g,34,50); p=p+A_([0,-.20])*ss(g,98,110); return g,c,R,p
def frame(f):
    d=SF(x_)-z_; c=C0.copy(); y=Y0.copy(); acid=np.zeros(len(P2)); near=np.full(len(P2),9.)
    for k in range(len(EV)):
        g,cc,R,p=ev(k,f); q=np.hypot(x_-cc[0],z_-cc[1])-R
        if R>.02: d=smin(d,q,.34*(1-ss(g,64,76))+.004); acid=np.maximum(acid,(q<.02)*ss(g,74,96)*(cc[1]<1.4))
        TH[k].hide_render=True
        sp_=ss(g,84,102); V=VR[k]; V.data=ST[int(round(sp_*6))]; fade=1-ss(g,114,136); put(V,(p[0],-.78-.30*(1-ss(g,34,60)),p[1]),(.3,.0,f*.02*(1-ss(g,30,50))+k),max(fade,1e-3),hide=fade<.03)
        h=ss(g,110,152)
        if h>0:   # the thread runs out of the bottom of the bubble
            s0=A_([cc[0],-1.0,cc[1]-BR+.35]); n=70; L=np.linspace(0,1,n); PT=sp([s0,(cc[0],-1.24,cc[1]-BR-.15),(cc[0]-.30,-1.30,cc[1]-1.35),(cc[0]+.15,-1.30,cc[1]-1.95),(-.5+k*.9,-1.30,-2.5),(-1.1+k*1.8,-1.30,-3.0)],200); hd=h*1.0; s=np.clip(hd-.52*L*min(1,h*2.2)*(1-.0*h),0,1)*199; Q=np.column_stack([np.interp(s,np.arange(200),PT[:,i]) for i in range(3)]); Q[:,0]+=.07*np.sin(L*30+f*.15)*np.clip(s/40,0,1); Q[:,2]+=.03*np.cos(L*24+f*.1); old=TH[k].data; TH[k].data=tubedr(Q,np.full(n,.032),rm,8); TH[k].hide_render=False
            if old.name not in {m.name for m in ST}: bpy.data.meshes.remove(old)
    out=1-sm((d+.02)/.04); mb=(1-sm((np.abs(d-.075)-.075)/.02)); c=paint(c,mb,(.94,.66,.42)); c=paint(c,(1-sm((np.abs(d-.075)-.016)/.012)),(.56,.24,.20)); c=paint(c,out,mix((.34,.15,.17),(.70,.40,.12),acid*.8)); y=y-.05*mb; y=y*(1-out)+out*(-1.0+1.25*np.sqrt(np.clip(-d/.55,0,1))*np.where(z_>SF(x_)+.1,1.8,1)); setv(FC,np.column_stack([x_,y,z_])); setc(FC,c); FC.data.update()
    for o,q,v,k in HP:
        g,cc,R,_=ev(k,f); b=(g-72-26*q)/16.; a=math.atan2(v[2],v[0]); rr=BR*(1.9-1.25*sm(np.clip(b,0,1))); put(o,(cc[0]+rr*math.cos(a),-1.18+.25*np.clip(b,0,1),cc[1]+rr*math.sin(a)),s=.040*min(1,max(0,b)*4+.01)*(1-ss(g,122,140))+1e-4,hide=b<=0 or g>140)
    t1=150 if MD=='fl' else 146
    for o,p,a,q in CP: u=ss(f,t1+42*q,t1+18+42*q); put(o,p+A_([.05*math.sin(f*.07+a),0,.05*math.cos(f*.06+a)]),(0,a+.1*math.sin(f*.05+a),0),max(u,1e-3),hide=u<=0)
    for o,b_,q,v,xe in NV:
        t0=(158 if MD=='fl' else 160)+66*q**.8; b=(f-t0)/46.; s0=A_([np.clip(-.5+1.1*v[0],-2.6,2.1),-1.30,-2.6+.6*v[2]]); s1=A_([xe,-1.30,float(SF(xe))-.25]); u=sm(np.clip(b/.62,0,1)); p=lerp(s0,s1,u); e=max(0,b-.62); p=p+A_([.8*v[0]*e,.6*e*(v[1]*.4+.3),3.4*e]); put(o,p,v+f*.02,max(1e-3,min(1,b*5)),hide=b<=0); put(b_,p,s=.20*min(1,max(b,0)*5+.01)*(1-ss(b,.52,.64))+1e-4,hide=b<=0 or b>.64)
    if MD=='ade':
        for o,e,a,q,v in AB:
            g,cc,R,p=ev(e,f); u=ss(g,-10+22*q,12+22*q) if e==0 else 1.; a2=a+(k:=0); rd=.44+.215; tg=A_([p[0]+rd*math.cos(a2),-1.02-.1*math.sin(a*3)+.28*ss(g,40,60),p[1]+rd*math.sin(a2)]); hid=ss(g,46,60) if True else 0; st=tg+A_([1.6*math.cos(a),0,1.5*math.sin(a)+.6]); d_=A_([math.cos(a2),math.sin(a2)]); s=1-ss(g,92,112); squeeze=1-.22*ss(g,44,60); tg[0]=p[0]+rd*squeeze*math.cos(a2); tg[2]=p[1]+rd*squeeze*math.sin(a2); put(o,lerp(st,tg,u),(0,math.atan2(-d_[0],-d_[1])+(1-u)*2*v[0],0),max(s,1e-3)*(1-.12*hid),hide=s<=.02)
        for o,x,z,a in FA: put(o,(x+.15*math.sin(f*.03+a),-.4,z+.12*math.cos(f*.04+a)),(0,a+f*.01,0),.8)
        for o,x in HK:
            s=float(SF(x)); dz=0; vis=True
            for k in range(2):
                g,cc,R,p=ev(k,f); 
                if abs(x-EV[k][0])<.62: w_=ss(g,34,46)*(1-ss(g,72,96)); vis=vis and w_<.5
            put(o,(x,-1.06,s-.03),(0,.12*math.sin(f*.1+x*3),0),hide=not vis)
        for o,q,x,v in SG: b=(f-140-70*q)/40.; put(o,(x+.5*v[0]*max(0,b),-1.25-.3*max(b,0),float(SF(x))-1.1+4.6*max(0,b)),s=.055*min(1,max(b,0)*5+.01),hide=not 0<b<1.2)
    view()
