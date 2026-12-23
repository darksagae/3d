BN=lambda:F_('bs',(.88,.78,.60),bump=.35,nscale=5,mottled=.2,coat=.15)
def bonecol(x,z,d): c=np.tile(A_([.90,.80,.62]),(len(x),1)); L=np.sin((z+.10*np.sin(x*1.3)+.06*np.sin(x*3+z))*15); c=c*(1+.045*L+.03*nz(np.column_stack([x,z]),6,3))[:,None]; return c
def bone(top,cells=True,z0=-6.8,y=-1.3,colx=None):
    hol=[(-3.7,-2.3),(-1.9,-3.1),(.3,-2.5),(2.1,-3.3),(3.9,-2.4),(-2.9,-4.6),(-.6,-4.5),(1.5,-5.0),(3.2,-4.7),(-4.6,-3.6),(-1.7,-5.9),(.6,-6.1)]
    def col(x,z,d):
        c=bonecol(x,z,d)
        for i,(a,b) in enumerate(hol): c=paint(c,(((x-a)/.44)**2+((z-b)/.23)**2)<1,(.36,.16,.12))
        return colx(c,x,z,d) if colx else c
    o=section((-6.3,6.3),top,z0,col,y=y,topcol=(.92,.82,.64),nx=520,nz_=380); G=[]
    if cells:
        cm=F_('ocy',(.76,.44,.52),bump=.2,coat=.3); r=R3(4)
        for i,(a,b) in enumerate(hol):
            G.append(inst(ball(cm,3,(.34,.12,.17),b=.05),(a,y-.03,b))); G.append(inst(ball(F_('nu'),3,(.15,.09,.10)),(a,y-.10,b)))
            for j in range(13): an=j/13*2*np.pi+r.normal(0,.1); u=np.linspace(0,1,14); R=r.uniform(.8,1.35); G.append(tube(np.column_stack([a+math.cos(an)*(.32+u*R)+.06*np.sin(u*8+j),0*u+y-.012,b+math.sin(an)*(.15+u*R*.8)+.05*np.sin(u*7+i)]),.016,cm,5))
    return list(o)+G
def oclast(R=1.55): return Cell(R,4,mem=F_('ocl',(.74,.42,.50),bump=.45,nscale=5),cyt=F_('occ',(.86,.60,.64),rough=.55),nuc=((-.55,.30,.17,.16,0),(-.20,.46,.18,.16,.4),(.18,.40,.17,.17,0),(.52,.26,.17,.15,.3),(-.02,.12,.17,.16,0),(-.36,.02,.15,.15,0),(.34,.02,.16,.15,0)),gran=((F_('lys',(.92,.52,.22),coat=.3),34,.03,.05),),rough=.05,squash=(1.35,.8,.80))
def oblast(s=.62,seed=1): return Cell(s,seed,mem=F_('obl',(.42,.52,.78),bump=.3),cyt=F_('obc',(.60,.70,.92),rough=.55),nuc=((0,.26,.32,.30,0),),gran=((F_('obg',(.88,.66,.50)),10,.05,.09),),rough=.05,squash=(.82,.85,1.05),l=4)
