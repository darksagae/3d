# morning weight: two feet on a dial scale. 0-20 still, 20-110 the legs swell a little and the needle climbs, 110-160 still
exec(open(HERE+'/leglib.py').read()); m=vmat('skin',rough=.44,bump=.16,ns=7,coat=.18,mott=.10); V,F,N=legmesh(.075); c=legcol(V); sw=swellf(V); L=[]
def turn(P,s): a=np.pi/2+.10*s; Q=P*A_([1,-s,1]); return np.column_stack([Q[:,0]*math.cos(a)-Q[:,1]*math.sin(a)+1.02*s,Q[:,0]*math.sin(a)+Q[:,1]*math.cos(a),Q[:,2]])
for s in (-1,1): L.append((cmesh(f'leg{s}',turn(V,s),F if s<0 else F[:,::-1],c,m),s))
nm=F_('nail',(.40,.23,.17),bump=.05,mottled=.05,coat=.7,rough=.22); v,f=ico(3)
for s in (-1,1):
    for y,r_,x,_ in TOE: q=v*A_([.62*r_,.60*r_,.16*r_]); q=np.column_stack([q[:,0]*math.cos(.42)-q[:,2]*math.sin(.42),q[:,1],q[:,0]*math.sin(.42)+q[:,2]*math.cos(.42)])+A_([x+.02,y,.03+r_+r_*.88]); obj(turn(q,s),f if s<0 else f[:,::-1],nm)
def slab(hx,hy,z0,z1,m,rd=.6,cx=0,cy=0,n=160):
    t=np.linspace(0,2*np.pi,n); e=.28; X=np.sign(np.cos(t))*np.abs(np.cos(t))**e*hx+cx; Y=np.sign(np.sin(t))*np.abs(np.sin(t))**e*hy+cy; R=[(0.,z1),(.90,z1),(.97,z1-.03),(1.,z1-.12),(1.,z0+.06),(.98,z0)]; V=np.vstack([np.column_stack([cx+(X-cx)*k,cy+(Y-cy)*k,np.full(n,z)]) for k,z in R]); return obj(V,grid(len(R),n),m)
body=F_('sbody',(.10,.16,.20),rough=.35,bump=.05,mottled=.05,coat=.5); mat_=F_('smat',(.035,.045,.05),rough=.7,bump=.5,nscale=14,mottled=.1,coat=0); slab(3.0,3.55,-.80,-.10,body,cy=-1.75); slab(2.75,2.35,-.12,-.02,mat_,cy=-.75)
DC=A_([0,-4.42,-.06]); face=F_('dface',(.86,.84,.78),rough=.4,bump=0,mottled=.02,coat=.3); rimm=F_('drim',(.62,.64,.66),rough=.2,bump=0,mottled=.02,coat=.8); tick=F_('tick',(.04,.04,.05),bump=0); ned=F_('ned',(.72,.04,.03),bump=0,coat=.4)
a=np.linspace(0,2*np.pi,80); rr=np.linspace(0,1,6); obj(np.stack([np.outer(rr,np.cos(a))*.82+DC[0],np.outer(rr,np.sin(a))*.66+DC[1],np.full((6,80),DC[2]+.02)],-1).reshape(-1,3),grid(6,80),face); tube(np.column_stack([np.cos(a)*.82+DC[0],np.sin(a)*.66+DC[1],0*a+DC[2]+.03]),.05,rimm,10)
EL=lambda q,k:A_([math.cos(q)*.82*k,math.sin(q)*.66*k,0])
for i in range(41): q=np.radians(200-220*i/40.); b=i%5==0; tube(np.vstack([DC+EL(q,.92)+[0,0,.03],DC+EL(q,.84)+[0,0,.03],DC+EL(q,.76 if not b else .66)+[0,0,.03]]),.012 if not b else .020,tick,6)
nd=tubed(np.array([[-.12,0,0],[.2,0,0],[.60,0,0]]),.024,ned,8); NE=inst(nd,DC+A_([0,0,.075])); inst(ball(rimm,3,(.075,.075,.04)),DC+A_([0,0,.08]))
fl=F_('floor',(.20,.085,.06),rough=.55,bump=.25,nscale=1.5,mottled=.3,coat=.15); g=np.linspace(-14,14,30); X,Y=np.meshgrid(g,g,indexing='ij'); obj(np.stack([X,Y,0*X-.82],-1).reshape(-1,3),grid(30,30),fl)
view=std((1.0,-14.6,9.6),(0,-1.75,.65),lens=44,fs=20); cyc.area('sk',(-7,-10,12),(0,-2,0),5,1300,(1,.95,.88))
def frame(f):
    s=ss(f,20,110)
    for o,k in L: W=V+N*(sw*s*.8)[:,None]; setv(o,turn(W,k)); setc(o,paint(c,s*np.clip(sw/.3,0,1)*.25,(.36,.19,.125)))
    NE.rotation_euler=(0,0,np.radians(128-26*s+.7*math.sin(f*.9)*math.exp(-((f-112)/18.)**2)))
