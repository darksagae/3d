# Helicobacter: swims in acid inside its own cloud (0-60), drills through the mucus (60-120), clings to the cells, inflammation (120-200)
exec(open(HERE+'/lib.py').read()); AC=Acid(120); wall(dict(I=.15)); mucus({},1.7,0,.26); r=R3(6); cl=see('amm',(.55,.95,.70),.10,rough=.5,coat=0); H=[]; sm2=ball(F_('nh3',(.42,.90,.58),coat=.3),2,(.035,)*3)
for i in range(7): e,FL=pylori(.62 if i==0 else .48); o=inst(ball(cl,4,(1.5,.75,.8),b=.08,fr=2),par=e,s=.56); H.append((e,FL,o,[(inst(sm2,par=e),r.normal(0,1,3),r.uniform()) for _ in range(14)],(-3.9+1.3*i if i else -.4),r.uniform(-1.9,-1.4),i*7))
N=[neutrophil(.30,i+2,l=3) for i in range(9)]; NP=[(x,z) for x,z in zip(r.uniform(-2.6,2.7,9),r.uniform(-2.6,-1.0,9))]; view=std((1.0,-11.2,3.0),(.05,0,-.1),fs=1.3)
def frame(f):
    AC.go(f)
    for i,(e,FL,o,A,x,y,d) in enumerate(H):
        g=f-d; a=ss(g,0,56); b=ss(g,52,118); z=4.6-2.2*a-2.05*b; px=x+(.9*a+.5*b)*(1 if i%2 else -1)*(-1); an=.55+.5*b; put(e,(px,y,z+.05*math.sin(f*.2+i)),(f*.35*(1-ss(g,118,130)),(an if i%2==0 else np.pi-an),0)); o.hide_render=False
        for q,v,u in A: k=(f/45.+u)%1; put(q,v/np.linalg.norm(v)*A_([1.,.5,.55])*(.2+.75*k))
    for i,(c,(x,z)) in enumerate(zip(N,NP)): u=ss(f,126+i*4,176+i*4); c.at((x,-1.36,z*u-5.*(1-u)),(0,i,0)); hide(c.e,u<=.02)
