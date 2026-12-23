# lining cells pull apart; plasma and protein leak out. 0..120
E_=Endo(); rb=Drift(20,(-7,7),(-.5,6),(1.6,4.8),1.0,.06); collagen(150,(-8,8),(-.9,5),(-6.5,-.45),4); r=R3(5)
pr=[blob(F_('alb',(.90,.80,.42),coat=.3),6,.16,1),blob(F_('fib',(.62,.76,.58),coat=.3),7,.20,2)]; P=[(inst(pr[i%2]),r.uniform(0,6,3),i*1.5+r.uniform(0,4),r.integers(-2,3),r.uniform(-1.9,-.5),r.normal(0,1,2),r.uniform(1.2,5.6)) for i in range(70)]; Q=[(inst(pr[i%2]),r.uniform(-6,6),r.uniform(-1.5,2),r.uniform(.6,3.6),r.uniform(0,6,3)) for i in range(34)]
view=std((.8,-12.4,1.2),(.2,0,-.8))
def frame(f):
    k=ss(f,10,45); E_.gap(.17*k); rb.go(f)
    for o,rt,t0,i,y,v,d in P:
        u=(f-t0-18)/46; x=(i+.5)*E_.w; a=min(max(u,0),1); b=max(0,min(u-1,1.4)); p=A_([x+v[0]*(1-a)*1.2,y,2.2*(1-a)-.15*a]); p=p+A_([v[0]*.75*b,0,-d*.72*b]); put(o,p,rt+f*.03,hide=u<0)
    for o,x,y,z,rt in Q: put(o,((x+f*.05+6)%12-6,y,z),rt+f*.02)
