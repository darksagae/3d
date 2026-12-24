# a big drop of fat (0-20) is covered by bile salts (10-62), breaks into small drops (62-116); lipase works on them (110-200); small micelles with fat pieces and vitamins sink to the brush of the gut wall (135-230). 0..230
exec(open(HERE+'/lib.py').read()); r=R3(6); view=std((.3,-13.4,1.2),(0,0,-.35),fs=2.6); C=A_([0,0,1.15]); R0=1.75
# brush border below
sec=F_('ent',(.84,.52,.46),bump=.3,nscale=3,coat=.25,mottled=.2); X=np.linspace(-7,7,200); Y=np.linspace(-1.6,5,80); Xg,Yg=np.meshgrid(X,Y,indexing='ij'); Z0=lambda x,y:-3.75+.12*np.cos(x*2.4)*np.cos(y*2.2); obj(np.stack([Xg,Yg,Z0(Xg,Yg)],-1).reshape(-1,3),grid(200,80)[:,::-1],sec); obj(np.vstack([np.column_stack([X,0*X-1.6,Z0(X,-1.6)]),np.column_stack([X,0*X-1.6,0*X-8])]),A_([[i,i+200,i+201,i+1] for i in range(199)]),sec); mv=tubedr([[0,0,-.05],[0,0,.2],[0,0,.40],[0,0,.445]],[.052,.052,.050,.022],F_('mvi',(.92,.66,.56),coat=.35),8)
for x in np.arange(-5.6,5.7,.135):
    for y in np.arange(-1.55,2.6,.135): xx,yy=x+r.normal(0,.012),y+r.normal(0,.012); inst(mv,(xx,yy,Z0(xx,yy)),(r.normal(0,.05),r.normal(0,.05),0))
fm=FATm(); v,f_=ico(5); B=obj(v*R0,f_,fm); N=34; q=fib(N)
D=[]; bs=bilesalt(1.15); v2,f2=ico(4)
for i in range(N):
    e=empty(); rr=r.uniform(.30,.52); inst(data(v2*rr*(1+.02*nz(v2,3,i))[:,None],f2,fm),par=e); n=max(10,int(60*rr*rr*1.9)); 
    for d in fib(n): o=inst(bs,d*(rr+.045),par=e); aim(o,d)
    hm=q[i]*A_([1.62,1.25,1.95])*r.uniform(.72,1.16)*1.55; D.append((e,rr,hm,r.uniform(0,6),r.uniform()))
# keep the drops apart at their final places
F_P=A_([d[2] for d in D]); F_R=A_([d[1] for d in D])+.10
for _ in range(200):
    d=F_P[:,None]-F_P[None]; n=np.linalg.norm(d,axis=2)+np.eye(N)*9; ov=np.clip(F_R[:,None]+F_R[None]-n,0,None); F_P=F_P+(d/n[...,None]*ov[...,None]*.25).sum(1); F_P[:,0]=np.clip(F_P[:,0],-2.7,2.7); F_P[:,1]=np.clip(F_P[:,1],-1.3,3); F_P[:,2]=np.clip(F_P[:,2],-2.45,2.75)
BS=[(inst(bs),d,r.uniform(),r.uniform(0,6,3)) for d in fib(420)]
lp=[]
for i in range(9): j=Jaw(LIP(),.30,i+2); lp.append((j,i))
ord_=np.argsort(F_P[:,1]-.25*F_R)[:9]
# micelles
vit=[F_('va',(.95,.52,.16),coat=.5),F_('vd',(.96,.92,.86),coat=.5),F_('ve',(.62,.82,.36),coat=.5),F_('vk',(.40,.24,.62),coat=.5)]; MC=[]
for i in range(30):
    e=empty(); inst(ball(fm,2),par=e,s=.085)
    for d in fib(16): aim(inst(bs,d*.135,s=.62,par=e),d)
    if i%2==0: inst(ball(vit[(i//2)%4],2),(.02,-.13,.03),s=.062,par=e)
    s=F_P[ord_[i%9]]; MC.append((e,s,A_([r.uniform(-2.7,2.7),r.uniform(-1.5,.2),-3.22]),r.uniform(),r.uniform(0,6)))
def frame(f):
    br=ss(f,62,112); wob=.05*math.sin(f*.12); sp=ss(f,40,66); W=1+(.035+.12*sp)*nz(v,2.2,3)*(.6+.4*math.sin(f*.09))+.05*sp*nz(v,4.2,7); setv(B,v*(R0*(1-br)**.6*W)[:,None]*A_([1+wob*.4,1,1-wob*.4])+C); B.hide_render=br>.985
    for o,d,u,rt in BS:
        a=ss(f,6+38*u,24+38*u); k=int(np.argmin(np.abs(v@d-1))); rs=R0*W[k]*(1-br)**.6+.05; far=d*A_([4.6,2.4,4.6]); p=C+far*(1-a)+d*rs*a; p=p+.1*A_([math.sin(f*.07+rt[0]),0,math.cos(f*.06+rt[1])])*(1-a); e0=A_(Vector(d).to_track_quat('Z','Y').to_euler()); put(o,p,e0+rt*(1-a),s=max(1-ss(f,66,104),1e-3),hide=f>104)
    for i,(e,rr,hm,ph,u) in enumerate(D):
        a=ss(f,64+14*u,104+14*u); s0=min(1,R0*.55/rr*.62); p=C+q[i]*(R0-rr)*.80*(1-a)+(F_P[i]-A_([0,0,.55])*0)*a+A_([0,0,0]); p=(C+q[i]*(R0-rr-.1))*(1-a)+(F_P[i]+A_([0,0,.62]))*a+.07*A_([math.sin(f*.06+ph),0,math.cos(f*.05+ph)])*a; eat=ss(f,124,226) if i in ord_ else 0; put(e,p,(ph*.2,.4*math.sin(f*.03+ph),0),s=max((.55+.45*a)*(1-.62*eat),1e-3)); hide(e,f<62)
    for (j,i) in lp:
        i0=ord_[i]; e,rr,_,ph,u=D[i0]; a=ss(f,104+4*i%17,128+4*i%17); b=(i*2.4)%6.28; c=A_(e.location); s=e.scale[0]; dr=A_([math.cos(b),-.55,math.sin(b)]); dr/=np.linalg.norm(dr); p=(c+dr*(rr*s+.27))*a+A_([4.6*(1 if math.cos(b)>0 else -1),-1.2,1.0+3*math.sin(b)])*(1-a); j.at(p,(0,math.atan2(dr[2],-dr[0]) if True else 0,0),.5+.5*math.sin(f*.35+i))
    for e,s0,en,u,ph in MC:
        t=(f-134-54*u)/44.; k=min(max(t,0),1); m=sm(k); p=(s0+A_([0,-.45,.62]))*(1-m)+en*m+A_([.25*math.sin(ph+3*k),0,0])*math.sin(np.pi*k); put(e,p,(0,ph+2*k,0),s=ss(k,0,.2)+1e-3); hide(e,t<=0)
