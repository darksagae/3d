# a neutrophil throws out its DNA as a net that traps bacteria. 0..120
c=neutrophil(1.7,3,rough=.06); r=R3(6); dm=F_('dnet',(.66,.72,.92),rough=.4,bump=.1,coat=.3); N=[]; collagen(50,(-7,7),(2.6,5),(-6,6),3)
for i in range(130):
    d=r.normal(0,1,3)*A_([1,.35,1]); d/=np.linalg.norm(d); a=d*1.3+A_([0,-.5,0]); b=d*r.uniform(3.2,6.); t=np.linspace(0,1,40)[:,None]; w=np.cross(d,r.normal(0,1,3)); P=a*(1-t)+b*t+w*np.sin(t*np.pi*r.uniform(1,3))*r.uniform(.2,.7)+r.normal(0,.25,3)*t**2*2; N.append((tube(P-0,r.uniform(.012,.03),dm,6),r.uniform(0,.5)))
B=[(cocci(R=.17),A_([d[0]*q,-.3+d[1]*.6,d[2]*q]),r.uniform(0,6,3)) for d,q in ((lambda v:(v/np.linalg.norm(v),r.uniform(2.7,4.6)))(r.normal(0,1,3)) for _ in range(22))]
view=std((.4,-13,.8),(0,0,0))
def frame(f):
    for o,q in N: k=ss(f,18+50*q,60+50*q); put(o,s=k+1e-4,hide=k<=.02)
    s=1-.12*ss(f,20,90)
    for (o,q),k in zip(c.nuc,range(9)): u=1-ss(f,14+4*k,50+4*k); o.scale=(1,1,1); o.hide_render=u<.02; setv(o,(q-q.mean(0))*max(u,.01)*A_([1+1.2*(1-u),1,1])+q.mean(0))
    for e,p,rt in B: w=1-ss(f,60,100); put(e,p+.25*w*np.sin(f*.09+rt),rt+f*.03*w)
