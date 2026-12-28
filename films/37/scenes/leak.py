# the kidney filter in section: blood above, urine below (built on film 34, scene barrier).
# MODE=leak: 0..30 healthy, 30..100 the podocyte feet melt together, from 90 on albumin pours through, loop 121..240
# MODE=immune: 0..70 immune clumps settle under the wall, 60..130 complement and neutrophils come, 120..160 the wall tears, red cells squeeze through until 240
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','leak'); LK_=MD=='leak'; r=R3(5); y0,y1=-1.2,4.2; ZE,ZM,ZF=1.25,.62,-.18
def prism(prof,m,n=16):
    q=A_(prof); c=q.mean(0); k=len(q); Y=[(y0,.0),(y0,.86),(y0+.06,.96),(y0+.16,1.)]+[(y,1.) for y in np.linspace(y0+.4,y1,n)]; V=np.vstack([np.column_stack([c[0]+(q[:,0]-c[0])*s,np.full(k,y),c[1]+(q[:,1]-c[1])*s]) for y,s in Y]); g=np.arange(k); F=np.vstack([np.column_stack([g+i*k,(g+1)%k+i*k,(g+1)%k+(i+1)*k,g+(i+1)*k]) for i in range(len(Y)-1)]); return data(V,F[:,::-1],m)
def oval(w,h,p=2.6,n=56): t=np.linspace(0,2*np.pi,n,endpoint=False); c,s=np.cos(t),np.sin(t); return np.column_stack([w*np.sign(c)*np.abs(c)**(2/p),h*np.sign(s)*np.abs(s)**(2/p)])
en=F_('enb',(.84,.32,.27),bump=.3,nscale=5,coat=.3); pd=F_('pod',(.60,.42,.74),bump=.3,nscale=5,coat=.25); SP=1.56; K_=np.arange(-6,6); WX=K_*SP; pads=prism(oval(.47,.23),en); PA=[(inst(pads),x+SP/2) for x in WX]
gm=see('gbs',(.90,.76,.46),.80,rough=.6); GL_=[(inst(prism(oval(6,.20,14),gm)),s) for s in (-1,1)]; CO_=collagen(46,(-9,9),(y0-.06,y0+.02),(ZM-.10,ZM+.10),3,r=(.012,.024),col=(.98,.86,.58)) if LK_ else []
FT=[(inst(prism(oval(.56,.34),pd)),x,int(k)) for k,x in zip(K_,WX+SP/2)]; sl=F_('slit',(.86,.80,.94),coat=.4); SLM=tubed(np.column_stack([np.linspace(-.5,.5,12),0*np.linspace(0,1,12),.03*np.sin(np.linspace(0,9,12))]),.020,sl,6); SL_=[(inst(SLM),x,y,int(k)) for k,x in zip(K_,WX) for y in np.arange(y0+.12,2.4,.20)]
LG=[]
for i,x in enumerate(WX+SP/2): c_=(-2.4 if x<0 else 2.6); LG.append((x,inst(tubedr(curve([[x,.8,ZF-.2],[x*.96+c_*.04,1.4,ZF-1.1],[c_+(x-c_)*.45,2.2,ZF-2.0],[c_,3.0,ZF-2.9]],40),np.linspace(.25,.42,40),pd,14))))
for c_ in (-2.4,2.6): inst(ball(pd,4,(1.7,1.0,1.0),b=.05),(c_,3.4,ZF-3.3))
al=beads([[-.20,0,.08],[.20,0,.08],[0,0,-.15],[0,.04,.10]],[.165,.165,.165,.12],F_('alb',(.96,.64,.20),bump=.35,nscale=8,coat=.35),j=.07); wa=ball(F_('wat',(.42,.68,.96),rough=.15,coat=.8,mottled=.03),2,(.050,)*3); na=ball(F_('nap',(.98,.92,.55),coat=.4,mottled=.04),2,(.070,)*3); ur=ball(F_('ure',(.50,.78,.44),coat=.4,mottled=.04),2,(.075,)*3)
RC=[(inst(rbcd(1.25)),A_([x,y,z]),rt,ph) for x,y,z,rt,ph in ((-3.6,1.6,4.8,(1.1,.3,0),0),(.6,2.6,5.3,(.4,.9,1),2),(4.4,1.6,4.7,(1.4,-.5,2),4))]
SM=[(inst([wa,wa,wa,wa,na,na,wa,ur][i%8]),r.uniform(),WX[3+int(r.integers(7))],r.normal(0,1,3),r.uniform(-1.0,.9)) for i in range(330 if LK_ else 230)]
AL=[(inst(al),r.uniform(-4.6,4.6),r.uniform(-.95,1.6),1.95+r.uniform(0,1.5),r.uniform(0,6,3)) for i in range(17 if LK_ else 11)]
OD=[k for k in K_ if k%2]; FA=[(inst(al),(i+.5*r.uniform())/30.,OD[1:5][i%4]*SP,r.uniform(-1.05,.6),r.normal(0,1,3)) for i in range(30)] if LK_ else []
if not LK_:
    im=F_('imm',(.26,.62,.34),bump=.5,nscale=8,coat=.3); HM=[]; 
    for i,(x,y) in enumerate(((-2.95,-.95),(-1.42,-.98),(1.70,-.96),(3.2,-.95),(-2.2,.4),(2.45,.5),(.12,.9),(-.72,-.2),(.95,-.1),(-3.6,.9),(3.9,.8))): HM.append((inst(blob(im,9,.36,i+3,sp=.45)),x,y,i*4.,r.normal(0,1,3)))
    igm=F_('igg',(.40,.66,.92),bump=.2,coat=.4); IG=beads([[0,0,0],[0,0,.11],[-.09,0,.20],[-.16,0,.28],[.09,0,.20],[.16,0,.28]],[.05,.05,.05,.06,.05,.06],igm,l=2); IGS=[(inst(IG,par=o),0) for o,*_ in HM for _ in range(3)]
    for j,(o,_z) in enumerate(IGS): a=j*2.1; o.location=(.26*math.cos(a),-.22,.24*math.sin(a)); o.rotation_euler=(0,-a+np.pi/2,0)
    c3=ball(glow('c3',(1.,.86,.30),.4),2,(.06,)*3); C3=[(inst(c3),HM[i%8],r.uniform(60,115),r.normal(0,1,3)) for i in range(70)]
    NE=[neutrophil(1.05,3+i) for i in range(2)]; RT=[(inst(rbcd(.62)),t0,y,v) for t0,y,v in zip(range(150,290,14),(-.55,.1,-.5,.2,-.6,0,-.5,.3,-.4,.1),r.normal(0,1,(10,3)))]
view=std((.6,-12.,2.6),(0,0,.55),fs=6.)
def frame(f):
    D=ss(f,30,100) if LK_ else 0; T=0 if LK_ else ss(f,118,165); cy=2*np.pi*f/120; op=lambda x:T*.62*np.sign(x)*math.exp(-(abs(x)/2.6)**2) if x!=0 else 0
    for o,x in PA: o.location=(x+op(x),0,ZE); o.scale=(1-.35*T*math.exp(-(x/1.2)**2),1,1+.25*(0 if LK_ else ss(f,80,140)))
    for x,o in LG: o.location.x=op(x)*1.1
    for o,s in GL_: o.location=(s*(5.98+.62*T),0,ZM)
    for i,(o,x,k) in enumerate(FT):   # the right hand neighbour is k+1; pairs (even slit) melt together
        p=.20*D*(1 if k%2 else -1)*(-1); p=-p if False else p; o.scale=(1+.24*D,1,1-.40*D); o.location=(x+(-.20*D if k%2==0 else .20*D)*(-1)*(-1)+op(x)*1.1,0,ZF+.06*D)
    for o,x,y,k in SL_: g=max(1-D*1.5*(.6+.4*math.sin(x*3+y*5)),0) if LK_ else (1-T*1.6 if abs(x)<.1 else 1); o.location=(x,y,ZF+.02); o.scale=(max(g,.001),1,1); o.hide_render=g<=.02
    for o,p,rt,ph in RC: put(o,p+A_([.35*math.sin(cy+ph),0,.15*math.cos(cy+ph)]),A_(rt)+.18*math.sin(cy+ph))
    for i,(o,u,x,v,y) in enumerate(SM):
        k=(u+f/120.)%1; wb=1-math.exp(-((k-.5)/.12)**2); z=6.3-11.6*k; zz=.10*math.sin(6.28*(k*3)+v[2]); put(o,(x+v[0]*1.35*wb*(1+.6*(k>.5))+zz*wb+.10*np.clip(v[1],-1.5,1.5),min(y,.7)*1.-.25,z),hide=k<.01)
    for i,(o,x,y,z,rt) in enumerate(AL): b=cy+rt[0]; put(o,(x+.30*math.sin(b),y,z+.34*math.cos(b+rt[1])+(0 if LK_ else .3)),rt+.35*np.sin(b+rt))
    for o,u,x,y,v in FA:
        n=f/120.+u; k=n%1; born=f-k*120; z=6.6-12.2*k; w=1-math.exp(-((z-.2)/1.35)**2); put(o,(x+.95*v[0]*w*(.7 if z>0 else 1.)+.06*v[1],y-.12,z),v+k*7,hide=k<.01 or born+.42*120<64)
    if LK_: return
    for o,x,y,t0,v in HM: u=ss(f,t0,t0+34); s=A_([x+.7*v[0],y-.2,7.2]); m=A_([round((x)/SP)*SP,y-.1,1.6]); e=A_([x,y,ZM-.27]); p=(1-u)**2*s+2*u*(1-u)*m+u*u*e; put(o,p+A_([op(x),0,0]),(0,(1-u)*4+v[2],0),s=.70+.30*u,hide=f<t0)
    for o,h,t0,v in C3: u=ss(f,t0-30,t0); e=A_([h[1]+.42*np.clip(v[0],-1.2,1.2),h[2]-.35,ZM-.20+.20*v[2]]); put(o,A_([e[0]+v[1],-1.5,6.8])*(1-u)+e*u+A_([op(e[0]),0,0]),hide=f<t0-30)
    for i,c in enumerate(NE):
        t0=70+i*16; u=ss(f,t0,t0+48); x=(-1.75,1.95)[i]; p=A_([x+(-2.6,2.6)[i]*(1-u),-.55,6.6*(1-u)+(2.62,2.72)[i]*u]); c.at(p+A_([.05*math.sin(cy*2+i),0,.05*math.cos(cy*2)]),(0,.5*(1-u)*(-1)**i+.05*math.sin(cy*2),0),(1.08,1,.94)); hide(c.e,f<t0)
    for o,t0,y,v in RT:
        k=(f-t0)/64.; K=min(max(k,0),1.35); z=np.interp(K,[0,.22,.40,.62,1.35],[7.,2.5,1.3,-.9,-5.2]); sq=math.exp(-((z-.35)/1.0)**2); put(o,(1.4*v[0]*(1-sq)*(.6 if z>0 else 1.)*(abs(z)/4.),y-.15,z),(v[1]*(1-sq),1.4*(1-sq)*v[2]+ (np.pi/2)*sq*0,0),s=(1-.52*sq,1,1+.35*sq),hide=k<=0)
