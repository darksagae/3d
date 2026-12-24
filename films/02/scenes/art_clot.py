# frames 0..100: the cap cracks, platelets stick, a red clot fills the lumen, flow stops
exec(open(f'{HERE}/scenes/_artery.py').read()); sp=cells(70)
pl=cyc.flesh('pl',(.93,.80,.62),sss=0,rough=.4,bump=.3,nscale=8,mottled=.15,coat=.2); v0,f0=kit.icosphere_pts(2); f0=np.array(f0); r_=np.random.default_rng(2); q=v0*(1+.35*np.abs(nz(v0,5,4)))[:,None]; pme=kit.mesh_obj('pme',q*np.array([.20,.20,.12]),f0,pl,link=False).data
fb=cyc.flesh('fb',(.95,.86,.74),sss=0,rough=.45,bump=.1,nscale=5,mottled=.1,coat=.1); dk=cyc.flesh('dk',(.24,.010,.012),sss=0,rough=.55,bump=.25,nscale=9,mottled=.3,coat=.04,nscale2=2.); dme=kit.mesh_obj('dme',Xr*.36,Fr,dk,link=False).data; PL=[];CL=[];FB=[]
def pos(x,a,u): s=dict(H=.92); r=float(lum(np.array(x),np.array(a),s)); return np.array([x,r*math.cos(a),r*math.sin(a)]),r
for i in range(170):
    x=.35+r_.normal(0,.55); a=A0+.02+abs(r_.normal(0,.45)); p,r=pos(x,a,0); d=np.array([0,-math.cos(a),-math.sin(a)]); PL.append((kit.instance('p',pme),p+d*r_.uniform(0,1)**1.4*.75,r_.uniform(8,34),r_.uniform(0,6,3),d))
for i in range(620):
    x=r_.normal(.2,1.15); a=r_.uniform(A0,A1); s=dict(H=.92); r=max(.2,float(lum(np.array(x),np.array(a),s))-.16); u=r_.uniform(0,1)**.5; CL.append((kit.instance('q',dme),np.array([x,r*u*math.cos(a),r*u*math.sin(a)]),34+38*np.clip(.15+.55*np.linalg.norm([x-.35,.0])/1.6+.5*r_.uniform(),0,1),r_.uniform(0,6,3)))
for i in range(90):
    P=[]; x=r_.normal(.2,1.); 
    for k in range(2): a=r_.uniform(A0,A1); xx=x+r_.normal(0,.8); r=float(lum(np.array(xx),np.array(a),dict(H=.92))); P.append(np.array([xx,r*math.cos(a),r*math.sin(a)]))
    t=np.linspace(0,1,14)[:,None]; c=P[0]*(1-t)+P[1]*t+np.sin(np.pi*t)*r_.normal(0,.35,3)*.6; me=kit.tube_mesh(f'fb{i}',c,.016,6); me.materials.clear(); me.materials.append(fb); FB.append((kit.instance('f',me),r_.uniform(40,70)))
WALL=-1.9
PHC=lambda f:(min(f,40)+(0 if f<40 else 22*(1-math.exp(-(min(f,100)-40)/22))+(4*math.sin(2*math.pi*(f-100)/40) if f>100 else 0)))/40
def frame(f):
    ck=float(sm((f-4)/14)); s=dict(H=.92,streak=1,core=1,crack=ck); setart(s); st=float(sm((f-38)/40)); vis=1-st
    ph=PHC(f); dn=9.5*float(sm((f-46)/46)); mv=(ph-PHC(46))*sp
    def drain(x,q):   # blood beyond the clot drains away smoothly; blood before it is held back
        x0=x-mv
        if f<=46: return x,False
        if x0>WALL: return x0+dn,x0+dn>XB
        return min(x,WALL-.9*(q*7.3%1)),False
    flow(ph,s,sp,mp=drain)
    for o,p,t0,r,d in PL: k=float(sm((f-t0)/9)); o.hide_render=k<=0; o.location=tuple(p*k+(p+np.array([-3.5,0,0])-d*-.6)*(1-k)); o.rotation_euler=tuple(r*(1+.6*(1-k)))
    for o,p,t0,r in CL: k=float(sm((f-t0)/10)); o.hide_render=k<=0; o.location=tuple(p+np.array([-2.6*(1-k),0,0])); o.rotation_euler=tuple(r+1.5*(1-k)); o.scale=(1,1,1)
    for o,t0 in FB: k=float(sm((f-t0)/10)); o.hide_render=k<=.02
    u=float(sm(f/90)); view((-3.4+1.2*u,-15.6+4.6*u,4.6-.9*u),(-.2+.5*u,0,-.2-.25*u))
