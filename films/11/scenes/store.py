# ferritin, a hollow ball of protein (loop 0-119): the front opens and shows the iron inside. MODE=empty: the iron leaves, ball after ball is empty (0-160)
exec(open(HERE+'/lib.py').read()); EM=os.environ.get('MODE')=='empty'; r=R3(8); C=A_([0,0,.85]); RB=1.95; P0=cage(RB); cs=[F_('fa',(.44,.42,.66),bump=.3,nscale=6,coat=.35),F_('fb',(.62,.52,.74),bump=.3,nscale=6,coat=.35)]
def block(m,sd,R): q=R3(sd); d=q.normal(0,1,3); d/=np.linalg.norm(d); e=np.cross(d,[0,0,1.]); e/=np.linalg.norm(e); return beads([d*t*R*1.15+e*s*R*.42 for t in (-.6,0,.6) for s in (-1,1)]+[d*0+np.cross(d,e)*.35*R],[R*.62]*6+[R*.6],m,l=3)
E0=empty(C); BK=[]; view_=A_([.10,-1,.12]); view_/=np.linalg.norm(view_)
for i,p in enumerate(P0): BK.append((inst(block(cs[i%2],i+3,.50),p,par=E0),p,float(p@view_/RB)))
fe=FE(.105); Q=[]; g=.205
for x in np.arange(-1.4,1.41,g):
    for y in np.arange(-1.4,1.41,g*.82):
        for z in np.arange(-1.4,1.41,g*.88):
            k=int(round(z/(g*.88))); j=int(round(y/(g*.82))); q=A_([x+g/2*((k+j)%2),y,z])
            if np.linalg.norm(q)<1.34 and q@view_>-.7: Q.append(q)
Q=A_(Q); Q=Q[np.argsort(-(Q@view_)+r.normal(0,.35,len(Q)))]; print(len(Q)); IR=[(inst(fe,par=E0),q,r.uniform(),r.normal(0,1,3)) for q in Q]
SM=[]; cg=beads(cage(.62),[.27]*24,cs[0],l=2); cg2=beads(cage(.62),[.27]*24,cs[1],l=2)
for i,(x,y,z) in enumerate(((-3.0,3.4,4.6),(2.9,3.0,4.1),(-3.4,4.2,-.6),(3.5,3.6,.2),(-1.2,5.0,5.8),(1.3,5.2,-3.4),(-2.4,3.4,-3.7),(3.4,4.4,-3.2),(.6,5.5,4.2))): SM.append((inst(cg if i%2 else cg2),A_([x,y,z]),r.uniform(0,6,3),[(inst(fe,s=.55),r.normal(0,1,3)) for _ in range(12 if EM else 0)]))
FR=[(inst(fe,s=.8),r.uniform(-4.3,4.3),r.uniform(-1.5,1.5),r.uniform(-2.6,4.8),r.uniform(0,6,3)) for _ in range(12)]
view=std((.9,-12.4,2.0),(0,0,.35),fs=1.5); N=len(IR)
def frame(f):
    lp=2*np.pi*f/120; E0.rotation_euler=(0,0,.16*math.sin(lp)) if not EM else (0,0,.0010*f-.04); op=1.
    for o,p,k in BK:   # front blocks stand off to the sides, like an opened shell
        fr=sm((k-.60)/.12); d=p/RB; side=p-view_*(p@view_); side/=np.linalg.norm(side)+1e-9; put(o,p+(side*.62+view_*.05)*fr*op,(0,0,0),s=1.)
    for n,(o,q,u,v) in enumerate(IR):
        w=.012*A_([math.sin(lp*2+v[0]*3),0,math.cos(lp*2+v[1]*3)])
        if EM:
            t=f-(6+100*n/N); e_=max(0,t); a=e_*e_/(e_+14.); go=1-math.exp(-a/10.); p=q+(view_*(1.5+.2*v[1])+A_([.25*v[0],0,.25*v[2]]))*go+A_([.105+.022*v[0],-.004,.050+.022*v[2]])*max(0,a-5); put(o,p+w,hide=abs(p[0])>6 or abs(p[2])>7 or p[1]<-9.5)
        else: put(o,q+w)
    for i,(o,p,rt,L_) in enumerate(SM):
        put(o,p+A_([.10*math.sin(lp+rt[0]),0,.10*math.cos(lp+rt[1])]),rt+A_([0,0,.25*math.sin(lp+rt[2])]))
        for j,(q,v) in enumerate(L_): t=max(0,f-(6+i*9+j*3)); d=v/np.linalg.norm(v); put(q,p+d*(.35+.045*t)+A_([0,-.3,0]),s=.55,hide=t<=0 or t>95)
    for o,x,y,z,ph in FR: put(o,(x+.25*math.sin(lp+ph[0]),y,z+.25*math.cos(lp+ph[1])))
