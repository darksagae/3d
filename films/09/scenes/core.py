# three thin cores of bone marrow, cut lengthwise (0-160), they rise one after the other: normal (cells and fat), empty (almost only fat), full (only cells)
exec(open(HERE+'/lib.py').read()); r=R3(31); RR=.80; HH=5.6; NX,NZ_=170,1000; XS=(-2.0,0.,2.0); PCT=(.62,.05,.98)
xg=np.linspace(-1,1,NX); zg=np.linspace(0,1,NZ_); X,Zz=np.meshgrid(xg,zg,indexing='ij'); CO=[]; bn=F_('cbn',(.90,.82,.66),bump=.3,nscale=6); vm=vmat('cor',rough=.45,bump=.25,ns=9,coat=.3)
for j,(x0,pc) in enumerate(zip(XS,PCT)):
    x=X.ravel()*RR; z=(Zz.ravel()-.5)*HH; q=R3(40+j); from_=cKDTree
    fz=[]; nf=1500 if pc<.2 else int(560*(1-pc))+2; tri=q.uniform([-RR,-HH/2],[RR,HH/2],(9000 if pc>.2 else 30000,2)); keep=[]
    fr_=q.uniform(.085,.125,9000 if pc>.2 else 30000)
    for i in range(len(tri)):
        if len(keep)>=nf: break
        if all((tri[i,0]-tri[k,0])**2+(tri[i,1]-tri[k,1])**2>((fr_[i]+fr_[k])*(.80 if pc<.2 else 1.02))**2 for k in keep): keep.append(i)
    C=tri[keep]; Rf=fr_[keep]; d,i=cKDTree(C).query(np.column_stack([x,z]),k=min(4,len(C))); g=(d-Rf[i]).min(1); fat=sm(-g/.012+.5)
    # bony beams
    w=nz(np.column_stack([x,z]),1.3,7+j); beam=sm((.13-np.abs(np.sin(z*1.75+1.1*w+.8*x+j)))/.05)*sm((1.5-np.abs(w-.2))/.4)
    cp=q.uniform([-RR,-HH/2],[RR,HH/2],(15000,2)); dc,ic=cKDTree(cp).query(np.column_stack([x,z])); hue=q.choice(4,15000,p=[.42,.20,.26,.12] if j<2 else [.10,.72,.12,.06]); TC=A_([(.40,.12,.38),(.46,.22,.60),(.66,.14,.16),(.74,.44,.52)])[hue[ic]]; cell=TC*(1-sm((dc-.020)/.012)[:,None])+A_([.72,.36,.42])[None]*sm((dc-.020)/.012)[:,None]
    c=cell*(1-fat[:,None])+A_([.96,.86,.62])[None]*(fat*(.86+.14*sm(-g/.05)))[:,None]; rim=np.exp(-(g/.010)**2)[:,None]*.35; c=c*(1-rim)+A_([.70,.44,.34])[None]*rim; c=c*(1-beam[:,None])+A_([.90,.80,.66])[None]*(1+.05*np.sin(z*60+3*w))[:,None]*beam[:,None]
    y=-.10*np.sqrt(np.clip(1-X.ravel()**2,0,1))+.016*(1-beam)-.012*fat; ed=.02*nz(np.column_stack([z,z*0]),6,3+j)*np.sign(x)*np.abs(X.ravel())**8; fo=cmesh(f'cf{j}',np.column_stack([x+ed,y,z]),grid(NX,NZ_),np.clip(c,0,1),vm)
    t=np.linspace(0,np.pi,30); zl=np.linspace(-HH/2,HH/2,60); BV=np.column_stack([np.tile(RR*np.cos(t),60),np.tile(RR*np.sin(t),60),np.repeat(zl,30)]); bo=obj(BV,grid(60,30),F_('cbk',(.62,.30,.30),bump=.4,nscale=5)); e=empty(); fo.parent=e; bo.parent=e; CO.append((e,x0,4+j*26))
fl=[(inst(rbcd(.5)),r.uniform(-8,8),r.uniform(4,7),r.uniform(-6,7),r.uniform(0,6,3),r.uniform(.8,1.2)) for _ in range(12)]; fog(3.4,.45); view=std((.4,-12.0,1.4),(0,0,.45),fs=1.6)
def frame(f):
    for e,x0,t0 in CO: k=ss(f,t0,t0+44); put(e,(x0,0,.75-8.2*(1-k)),(0,0,.16*math.sin(f*.04+x0)))
    for o,x,y,z,rt,sp in fl: X_=-8+(x+8+f*.04*sp)%16; put(o,(X_,y,z),rt+X_*.25)
