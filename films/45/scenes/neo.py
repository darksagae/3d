# in the brain of a newborn: too much yellow bilirubin for the albumin; what is free slips through the vessel wall and stains the nerve cells. 0..160
# MODE=light: baby skin under blue light; bilirubin in the skin changes shape (yellow to clear lemon) and is carried away by the blood. loop 0..119
exec(open(HERE+'/lib.py').read()); LI=os.environ.get('MODE')=='light'; r=R3(6); by=bilir(.40); alm=albumin(.40)
if not LI:
    view=std((.3,-13.4,1.0),(0,0,-.45),fs=2.6); ZV=2.75; TB=Tube(x=(-7.5,7.5),z=ZV,y=0,wall=.16,m=F_('ti',(.80,.32,.28),bump=.3)); TB.set(lambda x:.98+0*x); RB_=LoopRed(5,(-6,6),(.15,.5),(ZV-.4,ZV+.4),.46,160,4)
    ZN=[(-1.35,-1.25,1.05,1),(1.55,-2.35,1.0,2),(-2.9,-4.4,.95,3),(3.4,-.2,.8,4),(.3,-5.2,.9,5)]; NM,NC=F_('nem',(.66,.50,.56),bump=.3),F_('nec',(.90,.78,.80),rough=.55,bump=.3,nscale=6,mottled=.2); DM=[]; CN=[]
    for x,z,R,sd in ZN:
        m,c=F_('nm%d'%sd,(.66,.50,.56),bump=.3),F_('nc%d'%sd,(.90,.78,.80),rough=.55,bump=.3,nscale=6,mottled=.2); q=R3(sd+10); an=np.sort(q.uniform(0,2*np.pi,6))+np.arange(6)*.0; an=np.arange(6)*np.pi/3+q.uniform(-.25,.25,6)
        ce=Cell(R*.80,sd,mem=m,cyt=c,nucm=F_('nnu',(.50,.34,.60),bump=.25),nuc=((0,0,.36,.36,0),),gran=((F_('nis',(.56,.40,.66)),16,.04,.08),),feet=[((math.cos(b),0,math.sin(b)),.42,.05) for b in an],l=5); ce.at((x,0,z)); CN.append(ce)
        for j,b in enumerate(an):   # branches
            L=q.uniform(1.6,3.0)*(1.5 if j==0 else 1); t=np.linspace(0,1,40); d=A_([math.cos(b),.25,math.sin(b)]); n_=A_([-math.sin(b),0,math.cos(b)]); P=A_([x,0,z])+d*(R*.80*1.15+L*t)[:,None]+n_*(.28*np.sin(t*q.uniform(3,7)+j)*t)[:,None]; inst(tubedr(P,.17*R*(1-t)**.8+.028,m,9)); DM.append(P)
            for s_ in (-1,1): i=18; P2=P[i]+(d*.75+n_*s_*.7)*(1.1*t)[:,None]+n_*(.10*np.sin(t*6))[:,None]; inst(tubedr(P2,.055*(1-t)+.014,m,7))
    AL=[(inst(alm),p,r.uniform(0,6,3),inst(by)) for p in spread(11,((-3.6,3.6),(-1.1,-.5),(ZV-.72,ZV+.72)),.62,3)]
    FR=[(inst(by),r.uniform(-3.6,3.6),r.uniform(-.6,.6),r.uniform(),int(r.integers(4)),r.uniform(0,6,3),r.normal(0,1,3)) for _ in range(120)]
    bgm=F_('bn',(.34,.16,.17),rough=.8,bump=.3,nscale=2,coat=0.); obj(A_([[-12,4.6,9],[12,4.6,9],[12,4.6,-14],[-12,4.6,-14]]),A_([[0,1,2],[0,2,3]]),bgm)
    def frame(f):
        RB_.go(f); w=2*np.pi*f/160
        for o,p,rt,b in AL: x=(p[0]+3.8+7.6*f/160.)%7.6-3.8; s=min(1,5*(3.8-abs(x))+.01); q=A_([x,p[1],p[2]]); put(o,q,rt+A_([0,w,0]),s=s); put(b,q+A_([0,-.17,0]),(0,rt[1],0),s=s)
        for i,(x,z,R,sd) in enumerate(ZN): k=ss(f,56+14*i,120+12*i)*.92; ramp(F_('nm%d'%sd),mixc((.66,.50,.56),(.82,.58,.10),k)); ramp(F_('nc%d'%sd),mixc((.90,.78,.80),(.96,.78,.22),k)); CN[i].deform(lambda V:V*(1-.06*k))
        for o,x0,z0,u,c,rt,n in FR:
            t0=8+96*u; k=min(max((f-t0)/46.,0),1); ex=(x0+3.8+7.6*min(f,t0)/160.)%7.6-3.8; p0=A_([ex,-.95,ZV+z0]); wl=A_([ex+.2,-.9,ZV-1.25]); x,z,R,_=ZN[c]; b=rt[0]; en=A_([x+.55*R*math.cos(b)*abs(n[0])**.3,-.95,z+.55*R*math.sin(b)]); p=(1-sm(k))**2*p0+2*sm(k)*(1-sm(k))*(2*wl-.5*(p0+en))*1.+sm(k)**2*en; p=p+.03*A_([math.sin(f*.1+b),0,math.cos(f*.09+b)]); put(o,p,rt+A_([0,3*k,0]),s=.9*min(1,5*(3.8-abs(ex))+.01) if k<=0 else .9)
else:
    view=std((.3,-13.6,1.6),(0,0,-.35),fs=3.); ZT=1.75
    def colf(x,z,d): c=np.tile(A_([.93,.72,.62]),(len(x),1))*(1+.05*nz(np.column_stack([x,z]),2,3)+.03*nz(np.column_stack([x,z]),8,5))[:,None]; e=.55+.16*np.sin(x*2.6)+.08*np.sin(x*5.1+1); c=paint(c,(d<e),(.80,.50,.46)); cs=np.abs(np.sin(x*9+np.floor(d*9)*1.6))*np.abs(np.sin(d*28)); c=paint(c,(d<e)*(cs<.16)*.35,(.62,.32,.32)); c=paint(c,np.exp(-((d-e)/.035)**2)*.7,(.55,.26,.34)); c=paint(c,(d<.09),(.97,.84,.74)); return paint(c,.30+0*x,(.96,.78,.30))
    section((-7,7),lambda x,y:ZT+.07*np.sin(x*1.7)*np.cos(y*1.1)+.03*np.sin(x*4+y),-9.,colf,y=-1.1,back=5,topcol=(.96,.78,.60)); TB=Tube(x=(-7.5,7.5),z=-2.55,y=-1.95,wall=.13,m=F_('ti',(.80,.32,.28),bump=.3)); TB.set(lambda x:.72+0*x); RB_=LoopRed(6,(-6,6),(-2.0,-1.75),(-2.85,-2.25),.40,120,4)
    lp=bpy.data.lights.new('blu','AREA'); lp.energy=1050; lp.color=(.20,.42,1.); lp.size=7; lo=bpy.data.objects.new('blu',lp); scn.collection.objects.link(lo); lo.location=(0,-3.2,6.4); lo.rotation_euler=Vector((0,3.0,-5.)).to_track_quat('-Z','Y').to_euler()
    ph=ball(glow('pho',(.10,.30,1.),2.0),2,(.55,.55,2.6)); PH=[(inst(ph),r.uniform(-3.6,3.6),r.uniform(-1.5,-1.2),r.uniform(),r.uniform(.4,3.)) for _ in range(54)]
    lm=beads(A_([[-.13,0,-.10],[-.08,0,.03],[.05,0,.08],[.14,0,-.05]])*.42/.30*.5,.095*.42,F_('lum',(.80,.93,.62),coat=.6),l=2); BR=[(inst(by),inst(lm),r.uniform(-3.2,3.2),r.uniform(-1.3,.75),r.uniform(),r.uniform(0,6,3)) for _ in range(44)]
    def frame(f):
        w=2*np.pi*f/120; RB_.go(f)
        for o,x,y,u,d in PH: k=(2*f/120.+u)%1; put(o,(x+.12*(k-.5),y,5.6-(3.7+d)*k),(0,-.03,0),s=.055*min(1,10*k,6*(1-k))+1e-4)
        for a,b,x,z,u,rt in BR:
            k=(f/120.+u)%1; ch=ss(k,.36,.46); go=ss(k,.50,.76); fl=ss(k,.74,1.); p=A_([x,-1.34,z])+.05*A_([math.sin(w+rt[0]),0,math.cos(w+rt[1])]); q=A_([x*.8+.3,-2.05,-2.45+.25*math.sin(rt[2])]); p=p*(1-go)+q*go+A_([2.2*fl,0,0]); s=min(1,9*k)*(1-ss(k,.88,1.)); put(a,p,rt+A_([0,2*k,0]),s=1.35*s+1e-3,hide=ch>.5); put(b,p,(rt[0]*.2,rt[1]+2*k,0),s=1.5*s+1e-3,hide=ch<=.5)
