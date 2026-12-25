# four cups of urine on a clinic table: foam, cola, almost empty, cloudy. loop 0..119
exec(open(HERE+'/lib.py').read()); r=R3(4); NA_=72; th=np.linspace(0,2*np.pi,NA_)
def lathe(prof,m,flip=False): p=A_(prof,float); V=np.stack([p[:,0][:,None]*np.cos(th)[None],p[:,0][:,None]*np.sin(th)[None],np.repeat(p[:,1][:,None],NA_,1)],-1).reshape(-1,3); g=grid(len(p),NA_); return data(V,g[:,::-1] if flip else g,m)
Rz=lambda z:.98+.155*z   # inner radius of the cup at height z
gl=see('gla',(.66,.76,.80),.15,rough=.05,coat=1.); rimm=see('grim',(.80,.86,.90),.42,rough=.05,coat=1.); H=2.35
cup=lathe([[0,-.02],[.9,-.02],[1.02,.05]]+[[Rz(z)+.06,z] for z in np.linspace(.12,H,20)],gl); rim=tubed(np.column_stack([(Rz(H)+.04)*np.cos(th),(Rz(H)+.04)*np.sin(th),0*th+H]),.052,rimm,10); base=tubed(np.column_stack([.95*np.cos(th),.95*np.sin(th),0*th+.05]),.055,rimm,10)
def urine(h,col,em,rough=.08,alpha=1.): 
    m=glow('u%s'%(col,),col,em); m.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=alpha; m.node_tree.nodes['Principled BSDF'].inputs['Roughness'].default_value=rough
    return lathe([[0,.06],[.95,.06]]+[[Rz(z)-.01,z] for z in np.linspace(.10,h,16)]+[[Rz(h)-.05,h-.022],[Rz(h)*.7,h-.028],[0,h-.03]],m)
POS=[(-1.42,2.1,0.),(1.42,2.1,0.),(-1.42,-1.7,0.),(1.42,-1.7,0.)]; HT=[1.62,1.55,.34,1.55]; CO=[((.86,.46,.03),.05),((.070,.012,.004),0.),((.50,.17,.010),.02),((.70,.56,.20),.03)]
for p,h,(c,e) in zip(POS,HT,CO): inst(cup,p); inst(rim,p); inst(base,p); inst(urine(h,c,e,alpha=.86),p)
# foam: a thick layer of bubbles
bb=ball(see('bub',(.96,.88,.66),.50,rough=.08,coat=1.),2); FO=[]; x0,y0,_=POS[0]; h=HT[0]
for i in range(1900):
    a,q=r.uniform(0,2*np.pi),r.uniform(0,1)**.5; s=r.uniform(.030,.075)*(1 if r.uniform()<.9 else 1.6); lay=r.uniform(0,1); R=(Rz(h)-.03-s)*q; z=h-.02+lay*.26+.05*math.sin(a*3); FO.append((inst(bb),x0+R*math.cos(a),y0+R*math.sin(a),z,s,r.uniform(0,6.28),r.uniform()))
# cola: a few small bubbles on the edge; cloudy: slow clouds and threads
sb=ball(see('sbu',(.75,.45,.25),.6,rough=.1,coat=1.),2); [inst(sb,(POS[1][0]+(Rz(HT[1])-.06)*math.cos(a),POS[1][1]+(Rz(HT[1])-.06)*math.sin(a),HT[1]),s=r.uniform(.025,.05)) for a in r.uniform(2.6,6.8,26)]
cl=see('clo',(.86,.80,.58),.22,rough=.9,coat=0); cb=blob(cl,8,.30,5,sp=.8); CL=[(inst(cb),r.uniform(0,6.28),r.uniform(.1,.55),r.uniform(1.30,1.47),r.uniform(.4,.8),r.uniform(0,6,3)) for _ in range(30)]; thr=[(inst(tubed(curve([[0,0,-.3],[.1,.05,-.1],[-.08,0,.1],[.05,-.05,.3]],30),.016,F_('thr',(.98,.95,.86),coat=0),6)),r.uniform(0,6.28),r.uniform(.5,.9),r.uniform(1.36,1.45)) for _ in range(14)]
# table and wall
X,Y=np.meshgrid(np.linspace(-9,9,260),np.linspace(-9,11,260),indexing='ij'); P=np.column_stack([X.ravel(),Y.ravel()]); n1=nz(P*[.35,4.5],1.,3,24); n2=nz(P*[.6,14],1.,4,30); bo=np.abs(((P[:,1]/2.3+.36)%1)-.5); c=np.tile(A_([.42,.235,.125]),(len(P),1))*(1+.10*n1+.06*n2)[:,None]; c=paint(c,bo>.488,(.10,.05,.03)); cmesh('tab',np.column_stack([P,0*n1-.03]),grid(260,260)[:,::-1]*1,np.clip(c,0,1),vmat('tab',rough=.38,bump=.10,ns=2,coat=.35,mott=.08))
wl=obj(A_([[-16,11,-1],[16,11,-1],[16,11,16],[-16,11,16]],float),A_([[0,1,2,3]]),F_('wal',(.40,.52,.50),rough=.9,coat=0,bump=.05,mottled=.08))
view=std((0,-9.6,9.3),(0,.35,.15),fs=7.,bg=(.10,.11,.11)); cyc.area('w',(0,6.5,7),(0,0,0),8,260,(1,.96,.88))
for L_ in bpy.data.lights: L_.energy*=.62
scn.world.node_tree.nodes['Background'].inputs[1].default_value*=.55
def frame(f):
    c_=2*np.pi*f/120.
    for o,x,y,z,s,ph,u in FO:
        k=(u+f/120.)%1; g=sm(k/.12)*(1-sm((k-.93)/.07)) if ph<1.1 else 1.; put(o,(x,y,z-.03*k*(ph<1.1)),s=max(s*g*(1+.02*math.sin(c_+ph)),1e-3))
    for o,a,q,z,s,rt in CL: b=a+c_*(1 if s>.2 else -1); put(o,(POS[3][0]+q*math.cos(b)*.92,POS[3][1]+q*math.sin(b)*.92,z+.05*math.sin(c_*2+a)),rt+[0,0,c_],s=s)
    for o,a,q,z in thr: b=a+c_; put(o,(POS[3][0]+q*math.cos(b),POS[3][1]+q*math.sin(b),z+.04*math.sin(c_+a)),(.3*math.sin(a),0,b))
    view((.55*math.sin(c_),-9.6,9.3),(0,.35,.15))
