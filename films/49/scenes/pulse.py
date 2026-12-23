# short daily pulses of PTH wake the builders: a beam grows thicker. 0..160
exec(open(HERE+'/lib.py').read()); LS=[None]; OB=[oblast(.52,i+2) for i in range(9)]; pt=ball(glow('pth',(.25,.85,.95),.8),2,(.075,)*3); r=R3(3); P=[(inst(pt),r.uniform(-4.5,4.5),r.uniform(-1.6,1.),r.uniform(0,.9)) for _ in range(60)]; rb=Drift(9,(-7,7),(1.,6),(3.,5.6),.85,.05,2); view=std((.6,-12.6,1.9),(.1,0,-.3)); G=lambda f:sum(.42*ss(f,a+14,a+44) for a in (4,54,104))
def frame(f):
    if LS[0]: [bpy.data.objects.remove(o) for o in LS[0]]
    g=G(f); LS[0]=bone(lambda x,y:-1.5+g+.05*np.sin(x*1.7)+.04*np.sin(y*2),colx=lambda c,x,z,d:paint(c,(d<.42)*(1 if g>.01 else 0)*(1-d/.42)*.8,(.94,.56,.46))); rb.go(f)
    for i,c in enumerate(OB): x=-2.6+i*.65; c.at((x,-.75,-1.5+g+.62+.05*math.sin(f*.1+i)),sc=.7+.3*ss(f,6+i*2,26+i*2)); 
    for o,x,y,u in P: k=max((ss(f,a-6+14*u,a+16+14*u) if a-6+14*u<f<a+18+14*u else 0) for a in (4,54,104)); put(o,(x,y,5.6-5.8*k+.2*g),hide=k<=0 or k>=.999)
