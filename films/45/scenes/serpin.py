# in the lung: a red protein cutter (elastase) cuts gold elastic fibres. The blue trap (alpha one antitrypsin) offers its loop, the cutter bites, the trap snaps and throws it to the other end. 0..170
# MODE=stick: inside a liver cell the badly folded traps hook together into long chains and stay there. 0..150
exec(open(HERE+'/lib2.py').read()); SKK=os.environ.get('MODE')=='stick'; r=R3(8); view=std((.3,-13.4,1.6),(0,0,-.35),fs=2.8); tm=F_('a1at',(.36,.56,.80),bump=.3,nscale=6,coat=.4); tm2=F_('a1b',(.64,.70,.80),bump=.3,nscale=6,coat=.35); lp=F_('loop',(.98,.80,.30),coat=.6,bump=.1)
def trap(m,s=1.): q=R3(3); P=np.vstack([fib(22)*A_([.52,.42,.80])*s]); return beads(P,q.uniform(.21,.27,22)*s,m,l=3)
a=np.linspace(0,np.pi,9); LP=np.c_[np.cos(a)*.34,0*a-.05,.92+np.sin(a)*.42]
if not SKK:
    wall((.40,.15,.15)); eg=F_('ela',(.93,.74,.30),bump=.15,coat=.5); FB=[]
    for i in range(7):   # each fibre is two halves
        z=-2.2-.42*i; y=-.9+.35*(i%3); ph=r.uniform(0,6); cx=[-1.6,.0,1.5,-.5,2.4,-2.3,.9][i]; H=[]
        for sg in (-1,1): t=np.linspace(0,7,90); e=empty((cx,y,z)); inst(tubedr(np.c_[sg*t,0*t,.13*np.sin(1.4*(cx+sg*t)+ph)-.13*math.sin(1.4*cx+ph)],.085,eg,9),par=e); H.append((e,sg))
        FB.append(H)
    al=see('alv',(.92,.66,.60),.30,rough=.3); inst(ball(al,5),(0,3.2,3.0),s=2.9)
    en=[Jaw(F_('elas',(.84,.18,.14),bump=.3,nscale=6,coat=.4),.58,5+i) for i in range(3)]; TR=[]; tb=trap(tm); lb=[inst(ball(lp,2),s=.115) for _ in range(27)]
    for i in range(3): TR.append((inst(tb),lb[i*9:i*9+9]))
    nt=neutrophil(1.0,44)
    TP=[A_([-1.9,-1.1,2.4]),A_([.35,-1.1,3.0]),A_([2.35,-1.1,2.1])]
    def frame(f):
        w=f*.05; nt.at((-2.9+.03*f*0,-.6,-.55+.05*math.sin(w)),(0,.1*math.sin(w),0)); 
        for i,H in enumerate(FB):
            c=ss(f,30,40) if i==0 else ss(f,48,58) if i==2 else 0; [setattr(e,'rotation_euler',(0,sg*.16*c,0)) or setattr(e,'location',(e.location[0]*0+[-1.6,.0,1.5,-.5,2.4,-2.3,.9][i]+sg*.35*c,-.9+.35*(i%3),-2.2-.42*i-.10*c)) for e,sg in H]
        for j,(o,L) in enumerate(TR):
            t0=70+24*j; k=ss(f,20+8*j,60+8*j); p=A_([TP[j][0]*1.6,-1.1,7.])*(1-k)+TP[j]*k+.05*A_([math.sin(w+j),0,math.cos(w+j)]); bt=ss(f,t0+16,t0+22); sw=ss(f,t0+24,t0+36); lv=ss(f,t0+48,t0+76); dr=A_([.4,-.2,5.2])*lv; tilt=.18*math.sin(w+j)*(1-sw); put(o,p+dr,(0,tilt,0),s=1.,hide=lv>=1)
            for q,b in enumerate(L):   # the loop slides into the body when it snaps
                P=A_(LP[q])*(1-sw)+A_([.10*(-1)**q,-.50,.62-.155*q])*sw; put(b,p+dr+A_([P[0]*math.cos(tilt)+P[2]*math.sin(tilt),P[1],-P[0]*math.sin(tilt)+P[2]*math.cos(tilt)]),hide=lv>=1)
            st=[A_([-1.6,-1.15,-1.75]),A_([1.45,-1.15,-2.65]),A_([-.2,-1.15,-.2])][j]; k1=ss(f,6+8*j,28+16*j); k2=ss(f,t0-8,t0+18); s0=A_([-2.4,-1.2,-.4]); pe=s0*(1-k1)+st*k1; pe=pe*(1-k2)+(p+A_([0,-.05,1.62]))*k2; an=np.pi*sw; pe=pe if sw==0 else p+A_([1.62*math.sin(an)*1.0,-.05,1.62*math.cos(an)]); bite=(.5+.5*math.sin(f*.7))*(k1>.9)*(f<t0-8) if j<2 else 0; bite=max(bite,bt); en[j].at(pe+dr,(0,np.pi/2+an,0),bite,sc=(ss(f,2+8*j,12+8*j)+1e-3)*(1 if lv<1 else 1e-3))
else:
    wall((.62,.33,.24),4.2); bag=vmat('bag',rough=.4,bump=.2,ns=5,coat=.3); v,fF=ico(6); V=v*A_([3.35,1.6,3.5])*(1+.05*nz(v,2.2,4)+.02*nz(v,5,6))[:,None]; F=fF[(V[:,1]>-.55)[fF].all(1)]; o=obj(V+A_([0,0,.55]),F[:,::-1],F_('erin',(.52,.30,.46),bump=.3,nscale=4,coat=.3)); rim=np.linspace(0,2*np.pi,240); vr=np.c_[np.cos(rim),0*rim-.34,np.sin(rim)]; vr/=np.linalg.norm(vr,axis=1)[:,None]; R_=vr*A_([3.35,1.6,3.5])*(1+.05*nz(vr,2.2,4)+.02*nz(vr,5,6))[:,None]+A_([0,0,.55]); inst(tubedr(R_,.13,F_('erm',(.76,.50,.70),bump=.2,coat=.4),12)); rib=ball(F_('rib',(.34,.20,.46),coat=.3),2); [inst(rib,tuple(R_[i]*A_([1.055,1,1.055])+A_([0,-.05,-.03])),s=.10) for i in range(0,240,4)]
    me=trap(tm2,.62); lb=ball(lp,2); CH=[]; G=[((-2.3,2.5),(1.,-.25),8),((-2.0,.3),(1.,.20),7),((-1.75,-1.6),(1.,.16),6),((.3,3.0),(.6,-.7),4)]; n=0; TT=[]
    for g,((x,z),(dx,dz),m) in enumerate(G):
        d=A_([dx,0,dz]); d/=np.linalg.norm(d)
        for i in range(m): p=A_([x,-.85-.12*g,z])+d*.86*i+A_([0,0,.16*math.sin(i*1.3+g)]); TT.append((inst(me),[inst(lb,s=.075) for _ in range(5)],p,d,6+15*i+7*g,r.uniform(0,6,2),A_([r.uniform(-2.2,2.2),-1.,r.uniform(-1.8,3.0)])))
    ok=trap(tm,.62); OK=[(inst(ok),r.uniform(),r.uniform(0,6)) for _ in range(3)]
    def frame(f):
        w=f*.05
        for o,L,p,d,t0,ph,s0 in TT:
            k=ss(f,t0,t0+22); fr=s0+.35*A_([math.sin(w+ph[0]),0,math.cos(w*.8+ph[1])]); q=fr*(1-k)+(p+.05*A_([math.sin(w+p[0]),0,math.cos(w+p[0])]))*k; an=math.atan2(d[0],d[2])*k+(ph[0]+w*.6)*(1-k); vis=ss(f,t0-26,t0-10) if t0>26 else 1; put(o,q,(0,an,0),s=vis+1e-3); 
            for j,b in enumerate(L): a_=np.pi*j/4; lx,lz=.17*math.cos(a_),.56+.20*math.sin(a_)+.12*k; put(b,q+A_([lx*math.cos(an)+lz*math.sin(an),-.05,-lx*math.sin(an)+lz*math.cos(an)]),s=.075*vis+1e-3)
        for o,u,ph in OK: k=(f/75.+u)%1; put(o,bez((-1.5,-1.1,-2.),(1.5,-1.3,-1.8),(4.6,-1.2,-4.6),k),(0,ph+3*k,0),s=min(1,7*k,7*(1-k))*.95+1e-3)
