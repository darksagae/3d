# the filter wall in section: blood above, windows in the lining, membrane, podocyte feet with slits, urine space below.
# 0..119 loop: water, salt, sugar, urea pass, albumin and cells do not. 120..220: the wall is damaged, feet spread, albumin leaks
exec(open(HERE+'/lib.py').read()); r=R3(5); y0,y1=-1.2,4.2; ZE,ZM,ZF=1.25,.62,-.18
def prism(prof,m,n=16):   # closed outline in x,z pulled along y, with rounded front edge
    q=A_(prof); c=q.mean(0); k=len(q); Y=[(y0,.0),(y0,.86),(y0+.06,.96),(y0+.16,1.)]+[(y,1.) for y in np.linspace(y0+.4,y1,n)]; V=np.vstack([np.column_stack([c[0]+(q[:,0]-c[0])*s,np.full(k,y),c[1]+(q[:,1]-c[1])*s]) for y,s in Y]); g=np.arange(k); F=np.vstack([np.column_stack([g+i*k,(g+1)%k+i*k,(g+1)%k+(i+1)*k,g+(i+1)*k]) for i in range(len(Y)-1)]); return data(V,F[:,::-1],m)
def oval(w,h,p=2.6,n=56): t=np.linspace(0,2*np.pi,n,endpoint=False); c,s=np.cos(t),np.sin(t); return np.column_stack([w*np.sign(c)*np.abs(c)**(2/p),h*np.sign(s)*np.abs(s)**(2/p)])
en=F_('enb',(.84,.32,.27),bump=.3,nscale=5,coat=.3); pd=F_('pod',(.60,.42,.74),bump=.3,nscale=5,coat=.25); SP=1.56; WX=np.arange(-5,6)*SP
pads=prism(oval(.47,.23),en); [inst(pads,(x+SP/2,0,ZE)) for x in WX]   # windows are the gaps at WX
gb=F_('gbm',(.86,.72,.44),bump=.5,nscale=9,mottled=.25,rough=.6); G1=inst(prism(oval(9,.20,14),see('gbs',(.90,.76,.46),.80,rough=.6)),(0,0,ZM)); collagen(46,(-8,8),(y0-.06,y0+.02),(ZM-.10,ZM+.10),3,r=(.012,.024),col=(.98,.86,.58))
FT=[(inst(prism(oval(.56,.34),pd)),x) for x in WX+SP/2-.0]; sl=F_('slit',(.86,.80,.94),coat=.4); SL_=[(inst(tubed(np.column_stack([np.linspace(-.5,.5,12),0*np.linspace(0,1,12),.03*np.sin(np.linspace(0,9,12))]),.020,sl,6)),x,y) for x in WX for y in np.arange(y0+.12,2.4,.20)]
# legs that carry the feet to the cell body below
for i,x in enumerate(WX+SP/2): c_=(-2.4 if x<0 else 2.6); inst(tubedr(curve([[x,.8,ZF-.2],[x*.96+c_*.04,1.4,ZF-1.1],[c_+(x-c_)*.45,2.2,ZF-2.0],[c_,3.0,ZF-2.9]],40),np.linspace(.25,.42,40),pd,14))
for c_ in (-2.4,2.6): inst(ball(pd,4,(1.7,1.0,1.0),b=.05),(c_,3.4,ZF-3.3))
# blood
al=beads([[-.20,0,.08],[.20,0,.08],[0,0,-.15],[0,.04,.10]],[.165,.165,.165,.12],F_('alb',(.96,.64,.20),bump=.35,nscale=8,coat=.35),j=.07); wa=ball(F_('wat',(.42,.68,.96),rough=.15,coat=.8,mottled=.03),2,(.050,)*3); na=ball(F_('nap',(.98,.92,.55),coat=.4,mottled=.04),2,(.070,)*3); gl=ball(F_('glu',(.96,.96,.98),coat=.5,mottled=.04),2,(.10,.10,.075)); ur=ball(F_('ure',(.50,.78,.44),coat=.4,mottled=.04),2,(.075,)*3)
RC=[(inst(rbcd(1.25)),A_([x,y,z]),rt,ph) for x,y,z,rt,ph in ((-3.6,1.2,4.6,(1.1,.3,0),0),(.4,1.9,5.0,(.4,.9,1),2),(4.4,1.1,4.5,(1.4,-.5,2),4))]
SM=[(inst([wa,wa,wa,wa,na,na,gl,ur][i%8]),r.uniform(),WX[2+int(r.integers(7))],r.normal(0,1,3),r.uniform(-1.0,.9)) for i in range(330)]
AL=[(inst(al),r.uniform(-4.6,4.6),r.uniform(-.95,1.6),1.95+r.uniform(0,1.5),r.uniform(0,6,3)) for i in range(17)]; LK=[(inst(al),WX[2+int(k)],y,t0) for k,y,t0 in ((3,-.9,146),(5,-.75,154),(2,-.8,162),(4,-.95,170),(3,-.7,179),(5,-.9,188),(2,-.6,198))]
view=std((.6,-12.,2.6),(0,0,.55),fs=2.)
def frame(f):
    D=ss(f,122,175)
    for i,(o,x) in enumerate(FT): h=D*(.5+.5*math.sin(i*2.4)); o.scale=(1+.22*D*math.cos(i*1.7),1,1-.42*h); o.location=(x+.10*D*math.sin(i*3.1),0,ZF)
    for o,x,y in SL_: o.location=(x,y,ZF+.02); o.scale=(max(1-D*1.4*(.5+.5*math.sin(x*3+y*5)),.001),1,1); o.hide_render=D*(.5+.5*math.sin(x*3+y*5))>.55
    for o,p,rt,ph in RC: put(o,p+A_([.35*math.sin(2*np.pi*f/120+ph),0,.15*math.cos(2*np.pi*f/120+ph)]),A_(rt)+.18*math.sin(2*np.pi*f/120+ph))
    for i,(o,u,x,v,y) in enumerate(SM):
        k=(u+f/120.)%1; wb=1-math.exp(-((k-.5)/.12)**2); z=6.3-11.6*k; zz=.10*math.sin(6.28*(k*3)+v[2])
        X_=x+v[0]*1.35*wb*(1+.6*(k>.5))+zz*wb+.10*np.clip(v[1],-1.5,1.5); put(o,(X_,min(y,.7)*1.-.25,z),hide=k<.01)
    for i,(o,x,y,z,rt) in enumerate(AL):   # albumin meets the wall and turns back
        b=2*np.pi*f/120+rt[0]; put(o,(x+.30*math.sin(b),y,z+.34*math.cos(b+rt[1])),rt+.35*np.sin(b+rt))
    for o,x,y,t0 in LK:
        k=(f-t0)/46.; k_=max(0,min(k,1)); put(o,(x+.45*(1-sm(k_/.35))*math.sin(t0)+.35*sm((k_-.6)/.4)*math.cos(t0),y-.18,2.3+5.2*(1-sm((f-120)/(t0-120.)))-4.6*k_-.0),(t0+k_*2,k_,0),s=.86,hide=f<121)
