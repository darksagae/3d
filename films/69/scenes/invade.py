# a merozoite touches a red cell, turns its tip to it, pulls itself in; the membrane closes. 0..140
exec(open(HERE+'/lib.py').read()); V0=_Xr*2.5; RB=obj(V0,_Fr,RBCM()); RB.rotation_euler=(0,0,0); m=mero(.46); rb=Drift(9,(-9,9),(5,9),(-6,6),1.6,.05,3); O=[mero(.30) for _ in range(5)]; r=R3(4); OP=[(A_([r.uniform(-3,3),r.uniform(-1,2),r.uniform(2.4,5)]),r.uniform(0,6,3)) for _ in O]
Rm=rot((.95,0,.0)); W=V0@Rm.T; top=W[np.argmax((W@A_([0,-.35,1])-.9*np.abs(W[:,0]-.2)-1.3*np.abs(W[:,1]+.9)))]; view=std((.6,-13.5,3.4),(0,0,.5))
def frame(f):
    a=ss(f,0,28); b=ss(f,28,52); c=ss(f,56,112); n=A_([.10,-.42,.90]); n/=np.linalg.norm(n); hp=top+n*(.62+2.6*(1-a)); p_=hp-n*(1.32*c); jig=(1-a)*.5+.25*np.sin(np.pi*b); ax=n*-1.
    d=Vector(ax).to_track_quat('Z','Y').to_matrix(); R=Matrix.Rotation((1-b)*2.2,3,'Y')@d; put(m,p_,R.to_euler())
    D=W-top; h=D@n; rd=np.linalg.norm(D-h[:,None]*n,axis=1); w=np.exp(-(rd/(.50))**4); dep=1.35*c+.10*b; close=ss(f,96,130); lat=(D-h[:,None]*n)
    P=W-n*(dep*w)[:,None]*(1-close*.94) +(.06*np.sin(rd*7-f*.5)*np.exp(-(rd/1.3)**2)*b*(1-close))[:,None]*n; setv(RB,P); hide(m,close>.72)
    for e,(q,rt) in zip(O,OP): put(e,q+.12*np.sin(f*.06+rt),rt+f*.015)
    rb.go(f)
