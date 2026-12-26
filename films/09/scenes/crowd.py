# the marrow of marrow.py (0-160): one kind of young cell stops growing up and only divides; the violet blasts take the place of all others, the stream carries fewer red cells
exec(open(HERE+'/scenes/marrow.py').read()); _P=proto(blast(1,4,mem=F_('cbm',(.34,.24,.62),bump=.3)) if False else blast(1,4)); _S=A_([1.55,.0,-1.6]); _b=frame; NW=[]
for o,p,R,ft,ph,u in C:
    d=math.hypot(p[0]-_S[0],p[2]-_S[2]); t=6+13.5*d+16*u; R2=.42 if not ft else .44; NW.append((o,clone(_P,tuple(p),(0,ph,0),.4),p,R,ft,ph,t,min(R2,R*1.02) if not ft else R*.86,R3(int(ph*1e4)).uniform()))
XT=[]   # where a large fat cell or the giant was, several blasts come in
for o,p,R,ft,ph,u in C:
    if R>.6: 
        for k in range(5): a=ph+k*2*np.pi/5; XT.append((clone(_P,(0,0,0),(0,a,0),.3),p+(A_([R*(.60+.10*math.sin(ph*3+k*2.3))*math.cos(a+.25*math.sin(k*1.7+ph)),-.02,R*(.60+.10*math.sin(ph*3+k*2.3))*math.sin(a+.25*math.sin(k*1.7+ph))]) if k else A_([.1*R,-.12,0])),26+13.5*math.hypot(p[0]-_S[0],p[2]-_S[2])+6*k,R*(.36+.07*math.sin(ph*5+k*3))))
def frame(f):
    _b(f%120)
    for j,(o,a,q,p,rt,i) in enumerate(TV.c):
        lap=math.floor((i+p+f/20)*TV.sp/TV.per); born=lap*TV.per/TV.sp*20-(i+p)*20
        if j%10>9.5-6*ss(born,10,130): o.hide_render=True
    for o,n,p,R,ft,ph,t,R2,u in NW:
        k=ss(f,t,t+30); w=A_([.03*math.sin(2*np.pi*f/60+ph),0,.03*math.cos(2*np.pi*f/60+ph)]); stay=u<.05 and not ft and R<.6
        if stay: k=0
        put(o,p+w,s=max(1e-3,R*.98*(1-k)),hide=k>.99); big=R>.6; g=ss(f,t+8,t+38) if not stay else 0; put(n,p+w+A_([0,.01,0]),s=max(1e-3,(R2 if not big else R*.40)*g),hide=g<.02)
    for n,p,t,s in XT: g=ss(f,t,t+30); put(n,p,s=max(1e-3,s*g),hide=g<.02)
