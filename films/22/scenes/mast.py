# mast cell bursts its histamine granules. 0..120
c=mastcell(2.1,5,n=120); collagen(70,(-7,7),(-1,5),(-5,5),3,avoid=lambda p:(np.linalg.norm(p-A_([0,.6,0]),axis=1)<2.6).any() and p[:,1].min()<2.4)
h=ball(F_('hs',(.92,.42,.60),coat=.4,mottled=.05),2); r=R3(2); H=[]
for g in c.G:
    for _ in range(5): H.append((inst(h),g[1],g[3],r.normal(0,1,3),r.uniform(.05,.08)))
view=std((.4,-12.5,1.2),(0,0,0))
def frame(f):
    for o,p,s,q in c.G: d=p*[1,0,1]; n=d/np.linalg.norm(d); R=2.05; u=ss(f,8+60*q,34+60*q); put(o,p+n*max(0,R-np.linalg.norm(d))*u,s=s*(1-ss(f,32+60*q,38+60*q))+1e-4)
    for o,p,q,v,s in H: d=p*[1,0,1]; n=d/np.linalg.norm(d); u=(f-32-60*q)/40; put(o,n*2.05+A_([0,p[1],0])+(n*2.4+v*.9)*max(u,0)**.7,s=s,hide=u<=0)
