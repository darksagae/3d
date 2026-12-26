# red cells tied together by antibodies (0-180). MODE=coombs: coated cells, blue antibodies against antibodies join them. MODE=cold: big five-armed IgM ties them. MODE=wrong: antibodies and complement open the cells
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','coombs'); r=R3(14); G=ab_igg(s=1.35); B=ab_igg((.16,.42,.80),1.25,'agg'); GH=A_([.80,.50,.47])
def igm():
    P=[];Q=[]
    for k in range(5):
        a=k*2*np.pi/5; u=A_([math.cos(a),0,math.sin(a)]); w=A_([-math.sin(a),0,math.cos(a)]); 
        for d,s,q in ((.14,0,.055),(.24,0,.05),(.33,0,.05),(.41,.06,.05),(.50,.11,.055),(.41,-.06,.05),(.50,-.11,.055)): P.append(u*d+w*s); Q.append(q)
    return beads(A_(P)*1.12,A_(Q)*1.12,F_('igm',(.96,.62,.22),bump=.2,nscale=6,coat=.4),l=2)
M=igm(); CC=[(0,0,.75,1.05),(-1.55,.35,1.95,1.0),(1.55,.3,1.85,1.0),(-1.6,.4,-.50,1.0),(1.6,.25,-.55,1.0),(.05,.55,2.9,.95),(0,.5,-1.45,.95),(-2.9,.9,.8,.9),(2.95,.9,.65,.9)]; CL=[]; Y=[]
for i,(x,y,z,R) in enumerate(CC):
    c=RC(R); p=A_([x,y,z]); d=p-A_([0,.3,.75]); L_=np.linalg.norm(d); d=d/L_ if L_>.1 else A_([0,0,0.]); st=p+d*A_([.55,1,1.15])*1.35+A_([0,.2,0]); rt=A_([.25*math.sin(i*2.1),.35*math.sin(i*1.3+1),0]); r0=r.uniform(-1,1,3)*[1.1,1.1,2]; CL.append((c,p,st,rt,r0,30+i*12)); V0=DISC*R; N0=vnorm(V0)
    if MD=='coombs': Y+=[(inst(G),i,V0[j]+N0[j]*.13,N0[j],r.uniform(0,6)) for j in spots(V0,RF,26,r)]
# places between two neighbours
LK=[]
for i in range(len(CC)):
    for j in range(i+1,len(CC)):
        a,b=A_(CC[i][:3]),A_(CC[j][:3]); 
        if np.linalg.norm(a-b)<2.25:
            for s in ((-.35,.0,.38) if MD=='coombs' else (.16*(-1)**(i+j),)): u=(b-a)/np.linalg.norm(b-a); w=np.cross(u,[0,1,0]); LK.append(((a*CC[j][3]+b*CC[i][3])/(CC[i][3]+CC[j][3])+w*s*1.25+A_([0,-.42-.25*abs(s),0]),u,40+len(LK)*2.6+r.uniform(0,8),r.uniform(0,6.28),r.uniform(1.6,3)))
NEW=[(inst(B if MD=='coombs' else M),*q) for q in LK]; FR=[(inst(B if MD=='coombs' else M),A_([r.uniform(-3.4,3.4),r.uniform(-1.4,.5),r.uniform(-4.4,5.0)]),r.uniform(0,6,3)) for _ in range(12)]
hb=beads([[.09,.05,.05],[-.09,-.05,.05],[-.09,.05,-.05],[.09,-.05,-.05]],[.09]*4,F_('hbx',(.62,.035,.045),bump=.3,coat=.25),l=2); por=F_('mac',(.36,.66,.42),bump=.25,nscale=8,coat=.4); vt=[(.17*math.cos(a),.17*math.sin(a),0) for a in np.arange(10)*2*np.pi/10]; PO=beads(vt,[.062]*10,por,l=2); PR=[];HB=[]
if MD!='coombs':
    for i in range(len(CC)):
        c,p,st,rt,r0,t0=CL[i]; V0=DISC*c.R; N0=vnorm(V0); tb=74+i*9 if MD=='wrong' else (120+i*4 if i in (2,3,6) else 999)
        for q,j in enumerate(spots(V0,RF,7 if MD=='wrong' else 4,r)):
            PR.append((inst(PO),i,V0[j]+N0[j]*.02,N0[j],tb-26+q*3))
            if tb<900: HB+=[(inst(hb),i,V0[j],N0[j]*.8+r.normal(0,.45,3)+A_([0,-.35,0]),tb+r.uniform(0,40),r.uniform(.6,1.5),r.uniform(0,6,3)) for _ in range(9)]
view=std((.5,-12.0,1.7),(0,0,.6),fs=1.7)
def frame(f):
    T=[]
    for i,(c,p,st,rt,r0,t0) in enumerate(CL):
        k=ss(f,18+i*3,86+i*5); q=st*(1-k)+p*k+.10*(1-k*.8)*A_([math.sin(f*.04+i),0,math.cos(f*.035+i*2)]); a=r0*(1-k)+rt*k+.03*math.sin(f*.05+i); c.put(q,a); T.append((q,A_(Euler(tuple(a)).to_matrix()))); em=0
        if MD!='coombs':
            tb=74+i*9 if MD=='wrong' else (120+i*4 if i in (2,3,6) else 999); em=ss(f,tb,tb+46); sw=ss(f,tb-16,tb)*(1-em); V=DISC*(1-.5*sw)+SPH*.86*.5*sw; n=DISC; c.shape(V*(1-.05*em)+(.05*em*np.sin(V[:,0]*7+i)*np.cos(V[:,2]*6))[:,None]*n); c.col(RCOL*(1-em*.92)+GH*em*.92)
    for o,i,p,n,tw in Y: q,Rm=T[i]; put(o,q+Rm@p,aim(Rm@n,tw))
    for o,p,u,t0,tw,far in NEW:
        k=ss(f,t0,t0+40); d=A_([math.cos(tw),-.35,math.sin(tw)]); put(o,p+d*far*(1-k)*1.4,(tw*(1-k)+(.03*f)*(1-k),math.atan2(u[0],u[2])+(1.57 if MD=='coombs' else 0)+tw*(1-k),0))
    for o,p,ph in FR: put(o,p+.18*A_([math.sin(f*.04+ph[0]),0,math.cos(f*.035+ph[1])]),ph+f*.012)
    for o,i,p,n,t0 in PR: q,Rm=T[i]; k=ss(f,t0,t0+14); put(o,q+Rm@(p+n*(1-k)*.9),aim(Rm@n),s=k+1e-3,hide=k<.01)
    for o,i,p,v,t0,sp,ph in HB: t=max(0,f-t0); q,Rm=T[i]; put(o,q+Rm@p+(Rm@v)*sp*1.1*(1-math.exp(-t/38.))+A_([0,-.05,-.004*t]),ph+f*.02,s=ss(t,0,6)*(1-ss(t,75,110))+1e-3,hide=t<=0)
