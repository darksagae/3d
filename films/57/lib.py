# real brain + modelled arteries. x>0 is the patient's left, y<0 is the front
BR=organ('brain'); C0=A_([0,-92,1572.]); K=1/17.; W3=lambda P:(A_(P,float)-C0)*K
LAT=np.vstack([v for k,(v,f) in BR.items() if k not in('wm','cbl','pons','med','mid')]); 
_TL=cKDTree(LAT[LAT[:,0]>0][:,1:]); _LL=LAT[LAT[:,0]>0]
def lat(y,z,off=.9): i=_TL.query_ball_point([y,z],3.2); return (_LL[i,0].max() if i else 30)+off
def terr(V):  # 0 middle, 1 anterior, 2 posterior cerebral territory
    x,y,z=np.abs(V[:,0]),V[:,1],V[:,2]; a=((x<13)&(y<-48)&(z>1548))|((z>1606-.25*np.clip(x-13,0,40))&(x<30)&(y<-52)); p=(y>-40)|((z<1541)&(y>-92))|((x<24)&(z<1560)&(y>-95)); return np.where(a,1,np.where(p,2,0))
def brain(paintf=None,only=None,skip=(),alpha=None):
    m=vmat('brv',rough=.40,bump=.16,ns=3,coat=.4,mott=.10); O=[]
    if alpha: m.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=alpha
    for k,(V,F) in BR.items():
        if k in skip or k=='wm' and 'wm' not in (only or ()): continue
        c=np.tile(A_([.82,.54,.48]) if k not in('pons','med','mid') else A_([.88,.74,.64]),(len(V),1))*(1+.05*nz(V,.2,3))[:,None]
        if k=='cbl': c=c*A_([.92,.84,.84])*(1+.07*np.sin(V[:,2]*1.9+.3*np.abs(V[:,0])))[:,None]
        if paintf is not None: c=paintf(V,c,k)
        O.append((cmesh(k,W3(V),F,c,m),V,c))
    return O
AV=lambda:F_('avs',(.74,.05,.04),bump=.08,nscale=2,coat=.45)
def art(P,r0,r1,m=None,n=70,par=None):   # smooth tapering artery through points (mm)
    P=A_(P,float); s=np.linspace(0,1,len(P)); from scipy.interpolate import PchipInterpolator as PI; Q=PI(s,P)(np.linspace(0,1,n)); return inst(tubedr(W3(Q),np.linspace(r0,r1,n)*K,m or AV(),12),par=par)
def base_arteries(ane=False):
    O=[art([(5,-86,1470),(3,-92,1492),(0,-100,1508),(0,-108.5,1524),(0,-109,1540)],1.9,1.8),art([(-5,-86,1470),(-3,-92,1492),(0,-100,1508)],1.9,1.8)]
    for s in (1,-1):
        O+=[art([(20*s,-112,1440),(17*s,-114,1480),(15*s,-118,1515),(14*s,-121,1535),(13*s,-122,1547)],2.6,2.2),art([(13*s,-122,1547),(22*s,-123,1549),(33*s,-121,1551),(44*s,-117,1554)],1.9,1.5),art([(13*s,-122,1547),(8*s,-129,1549),(3.4*s,-134,1551),(2.4*s,-146,1553),(1.8*s,-160,1562),(1.6*s,-166,1580)],1.5,.8),art([(0,-109,1540),(7*s,-109,1541.5),(14*s,-104,1542),(21*s,-92,1543),(20*s,-74,1544),(15*s,-52,1546),(10*s,-34,1550)],1.6,.8),art([(13*s,-121,1546),(12.5*s,-114,1543),(11*s,-107.5,1541.6)],.8,.8),art([(0,-107,1530),(9*s,-105,1528),(20*s,-94,1524),(32*s,-80,1522)],.8,.4),art([(0,-101,1510),(8*s,-98,1508),(18*s,-84,1505),(26*s,-66,1503)],.8,.4)]
    O.append(art([(3.4,-134,1551),(0,-134.6,1551),(-3.4,-134,1551)],.8,.8)); return O
PATHS=[[(-118,1557),(-128,1566),(-138,1577),(-146,1590)],[(-118,1557),(-122,1572),(-126,1590),(-124,1606)],[(-116,1558),(-110,1572),(-108,1590),(-106,1610)],[(-114,1558),(-100,1570),(-92,1588),(-88,1608)],[(-112,1558),(-92,1566),(-76,1580),(-66,1598)],[(-110,1557),(-86,1561),(-66,1566),(-50,1574)],[(-114,1555),(-96,1549),(-78,1547),(-58,1551)],[(-120,1553),(-118,1543),(-112,1535),(-100,1530)]]
def mca(m=None,f0=1.): 
    O=[]
    for P in PATHS:
        q=np.linspace(0,1,46); s=np.linspace(0,1,len(P)); y,z=[np.interp(q,s,A_(P)[:,i]) for i in (0,1)]; y=y+1.5*np.sin(q*14+P[1][0]); z=z+1.2*np.cos(q*11+P[1][1]); x=A_([lat(a,b) for a,b in zip(y,z)]); x=np.convolve(np.r_[[x[0]]*4,x,[x[-1]]*4],np.ones(9)/9,'valid'); O.append((inst(tubedr(W3(np.column_stack([x,y,z])),np.linspace(1.15,.35,46)*K*f0,m or AV(),9)),np.column_stack([x,y,z])))
    return O
