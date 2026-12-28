# collagen: an enzyme that needs vitamin C adds hydroxyl groups to three chains, then they wind into a rope that holds. Below, without vitamin C, the rope slips apart. 0..240
r=R3(4); c3=[F_('ca%d'%i,c_,rough=.38,bump=.12,mottled=.12,coat=.3) for i,c_ in enumerate(((.82,.52,.26),(.26,.50,.72),(.72,.30,.34)))]; N=84; X=np.linspace(-6.6,6.6,N); bd=[ball(m,3,b=.05,fr=4,seed=i) for i,m in enumerate(c3)]
view=std((.4,-13.0,.8),(0,0,0)); oh=beads([[0,0,0],[.12,0,.09]],[.085,.055],glow('oh',(1.,.86,.40),1.0),l=2); br=tubed([[0,0,-.5],[0,.02,0],[0,0,.5]],.035,glow('hb',(.95,.90,.75),.8),6)
fc=F_('fbm',(.74,.42,.46),bump=.3)
ROPE=[]
for z0 in (1.75,-2.35): ROPE.append((z0,[[inst(bd[k],s=.165) for _ in X] for k in range(3)],[(inst(oh),i,(i//3)%3) for i in range(2,N-2,3)],[(inst(br),i,(i//3)%3) for i in range(3,N-3,3)]))
enz=blob(F_('p4h',(.40,.62,.50),bump=.3),16,.62,3,sp=.62,l=4); hole=ball(F_('fe',(.78,.34,.10),rough=.25,coat=.5),3); vc=beads([[0,0,0],[.15,0,.02],[.20,0,.16],[.06,0,.24],[-.07,0,.14],[-.18,0,.24],[-.32,0,.16],[.30,0,-.08],[.34,0,.22]],[.095,.095,.09,.095,.09,.095,.08,.075,.075],F_('asc',(.96,.62,.10),rough=.25,coat=.5),l=2)
E1=inst(enz,s=.95); E2=inst(enz,s=.95); F1=inst(hole,s=.13); F2=inst(hole,s=.13); VC=[(inst(vc),r.uniform(-3.4,3.4),r.uniform(3.2,5.4),r.uniform(0,6,3),r.uniform()) for _ in range(16)]
def pos(k,x,wd,z0,loose,f,seed):   # wd: 0 separate chains, 1 wound; loose: comes apart again
    ph=2*np.pi*k/3; a=x*1.9+ph+f*.012; w=wd*(1-loose); y=.27*np.cos(a)*w; z=.27*np.sin(a)*w; s0=(k-1)*.95; 
    z=z+(1-wd)*(s0+.16*np.sin(x*1.1+k*2+f*.05)); y=y+(1-wd)*.10*np.cos(x*1.3+k)
    z=z+loose*(s0*1.05+.34*np.sin(x*1.15+k*2.1+f*.045)+.12*np.sin(x*3.1+k+f*.08)); y=y+loose*.25*np.cos(x*1.4+k*1.7); return np.column_stack([x,y,z0+z])
def frame(f):
    for ri,(z0,O,H,B) in enumerate(ROPE):
        front=-8+15*ss(f,82,160); wd=sm((front-X+1.2)/2.4); ex=-6.4+13*ss(f,6,78); loose=0*X if ri==0 else sm((ss(f,166,226)*9.5-np.abs(X-.8)*.0-(6.8-np.abs(X)*.0)*0-(np.abs(X+.2)))/3.0)*ss(f,164,196)
        P=[pos(k,X,wd,z0,loose,f,k) for k in range(3)]
        for k in range(3):
            for o,p in zip(O[k],P[k]): o.location=p
        for o,i,k in H:
            on=ss(ex-X[i],0,.5) if ri==0 else 0; w_=float(wd[i]); c=np.mean([P[q][i] for q in range(3)],0); d=(P[k][i]-c)*w_+A_([0,-.35,.9])*(1-w_)*.27; d/=np.linalg.norm(d)+1e-6; put(o,P[k][i]+d*.17,(0,-math.atan2(d[2],d[0]),0),s=1.15*on+1e-3,hide=on<=0)
        for o,i,k in B:
            on=ss(front-X[i],1.4,3.0) if ri==0 else 0; p,q=P[k][i],P[(k+1)%3][i]; d=q-p; put(o,(p+q)/2,A_(Vector(d).to_track_quat('Z','Y').to_euler()),s=(1.6*on+1e-3,1.6*on+1e-3,np.linalg.norm(d)),hide=on<=0)
    ex=-6.4+13*ss(f,6,78); bob=.06*math.sin(f*.12); put(E1,(ex,.55,1.78+bob),(0,.12*math.sin(f*.1),0)); put(F1,(ex+.1,-.52,2.42+bob)); 
    e2=-6.4+4.6*ss(f,6,50); put(E2,(e2,.55,-2.32),(.0,.3,.1)); put(F2,(e2+.1,-.52,-1.68))
    for i,(o,x,z,rt,u) in enumerate(VC):
        if i<2: put(o,(ex-.45+.95*i,-.62,2.62+bob+.12*i),(0,.4*i,0),s=1.15)
        else: put(o,(x+.25*math.sin(f*.03+u*9),-.3-.5*u,z+.18*math.sin(f*.04+u*7)),rt+f*.012,s=.95)
