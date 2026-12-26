# cotton touches normal skin: the signal runs up the arm (0-70); it touches the pale patch: nothing (80-140); the cotton leaves (145-170); a hand takes the hand (175-225), hold to 240
exec(open(HERE+'/lib.py').read()); r=R3(6)
V,F,J=hand(arm=7.8); N=normals(V,F); PC=A_([.04,.45,-2.15])
def pmask(P): d=np.hypot((P[:,0]-PC[0])/.42,(P[:,2]-PC[2])/.74)*(1+.20*nz(P,2.9,8)+.05*nz(P,8,2)); return 1-sm((d-.90)/.22),np.exp(-((d-1.0)/.12)**2)
C0,_=handcol(V,F,J); m,e_=pmask(V); back=np.clip(N[:,1]*2+.6,0,1); C0=paint(C0,m*back*.88,(.50,.315,.225)); C0=paint(C0,e_*back*.30,(.42,.15,.08)); H=handobj(None,V,F,C0); H.rotation_euler=(0,0,math.pi)
# fine hairs, absent from the patch
hm=F_('hair',(.02,.015,.012),rough=.5); idx=np.where((V[:,2]<-.6)&(V[:,2]>-7.5)&(N[:,1]>.15))[0]; hb=tubedr([[0,0,0],[.02,.05,-.05],[.03,.075,-.13],[.03,.085,-.20]],A_([.0030,.0027,.002,.0007]),hm,4)
for i in r.choice(idx,300,replace=False):
    if pmask(V[i:i+1])[0][0]<.15: inst(hb,V[i]-N[i]*.004,(r.normal(0,.25),r.normal(0,.3),r.normal(0,.5)),r.uniform(.7,1.2),par=H)
# nerve that shines through the skin; V-coordinates (local)
NP=A_([[.10,.4,-.35],[.16,.4,-1.0],[.30,.4,-1.7],[.50,.4,-2.7],[.32,.4,-3.8],[.22,.4,-7.8]]); TW=[A_([[.30,.4,-1.7],[.12,.4,-2.15],[.02,.4,-2.7]]),A_([[.42,.4,-2.7],[.15,.4,-3.0],[-.10,.4,-3.2]])]
def along(P):
    L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; b=np.full(len(V),9.); at=np.zeros(len(V))
    for p,q,l0 in zip(P[:-1],P[1:],L[:-1]): d=q-p; n=np.linalg.norm(d); t=((V-p)@d/n/n).clip(0,1); e=V-p-t[:,None]*d; e=np.hypot(e[:,0],e[:,2]); k=e<b; b[k]=e[k]; at[k]=(l0+t*n)[k]
    return b,at
B0,A0=along(NP); BT=[along(P) for P in TW]
# examiner: pinching hand with cotton
PF=[(1.0,.80,.32),(.95,.95,.45),(.85,1.05,.55),(.75,1.05,.6)]; V2,F2,J2=hand(PF,tp=[(.42,-.12,.38),(.90,-.68,.86),(.86,-1.20,1.32),(.70,-1.56,1.80)],arm=5.); C2,_=handcol(V2,F2,J2); H2=handobj(None,V2,F2,C2,'ex'); sleeve(H2)
ct=F_('cot',(.95,.95,.93),rough=.95,bump=.5,nscale=14,mottled=.04,coat=0); TIP=A_([.62,-2.30,2.10])
for k in range(130): q=r.normal(0,1,3); q/=np.linalg.norm(q); a=A_([.62,-1.62,2.06]); b=TIP+q*A_([.17,.10,.17]); mid=(a+b)/2+q*A_([.13,.07,.13]); inst(tubedr([a,mid,b],A_([.018,.016,.004]),ct,4),par=H2)
# examiner: open hand that takes the patient's hand
V3,F3,J3=hand([(.42,.42,.22),(.42,.45,.24),(.44,.45,.25),(.48,.46,.26)],tp=[(.42,-.12,.38),(1.02,-.34,.98),(1.28,-.62,1.50),(1.30,-.90,1.90)],arm=5.); C3,_=handcol(V3,F3,J3); H3=handobj(None,V3,F3,C3,'ex2'); sleeve(H3)
world(col=(.28,.17,.15),k=.85,bg=(.034,.018,.018)); cyc.area('k',(-7,-9,7),(0,0,-1),4,1500,(1,.95,.88)); cyc.area('r',(7,6,5),(0,0,-1),4,1100,(1,.72,.58)); cyc.area('f',(6,-12,-4),(0,0,-1),8,420,(.86,.91,1)); c_=kit.camera(46); c_.data.dof.use_dof=False; kit.look(c_,(1.0,-13.6,.1),(.22,0,-.55))
W1=A_([-.12,-.40,-.85]); W2=A_([.10,-.44,-2.15]); OUT_=A_([6.5,-3.2,-1.2])   # where the cotton touches, in the world
Y_=A_([.80,-.56,.22]); Y_/=np.linalg.norm(Y_); Z_=A_([-.34,.02,.94]); Z_-=Y_*(Z_@Y_); Z_/=np.linalg.norm(Z_); AX=(np.cross(Y_,Z_),Y_,Z_)
def tip(o,w): p=A_(w)-(AX[0]*TIP[0]+AX[1]*TIP[1]+AX[2]*TIP[2]); basis(o,*AX,p)
def frame(f):
    lift=lambda a,b:.55*math.sin(math.pi*np.clip((f-a)/(b-a),0,1)); u0,u1,u2=ss(f,0,24),ss(f,66,90),ss(f,144,172); w=OUT_*(1-u0)+W1*u0; w=w*(1-u1)+W2*u1; w=w*(1-u2)+OUT_*u2; w=w+A_([0,-lift(66,90),0]); br=.03*math.sin(f*.5); 
    if 24<=f<62 or 92<=f<142: w=w+A_([br,0,.05*math.sin(f*.35)])
    tip(H2,w); hide(H2,f>173)
    c=C0.copy(); k=.30; c=paint(c,np.exp(-(B0/.05)**2)*back*k*(1-.75*m),(.78,.52,.24))
    for t0 in (27,37,47): s=(f-t0)*.17; 
    for t0 in (27,37,47,57):
        s=(f-t0)*.19-0.05
        if s>0: c=paint(c,np.exp(-(B0/.095)**2)*np.exp(-((A0-.62-s)/.26)**2)*back,(1.,.88,.42))
    if 24<f<66: c=paint(c,.5*np.exp(-((V[:,0]-.10)**2+(V[:,2]+.95)**2)/.05)*back*(ss(f,24,30)*(1-ss(f,58,66))),(1.,.85,.45))
    setc(H,c); H.data.update()
    v=ss(f,176,222); e1,e2,e3=A_([-.22,0,-.975]),A_([0,-1.,0]),A_([-.975,0,.22]); basis(H3,e1,e2,e3,A_([7.5,-2.0,-1.8])*(1-v)+A_([1.55,-.62,1.05])*v); hide(H3,f<175)
