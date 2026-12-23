# frames 0..120: the finished clot melts from its edges, flow returns; the plaque stays behind
src=open(f'{HERE}/scenes/art_clot.py').read(); exec(src); fr0=frame
def frame(f):
    fr0(100); u=f/120.; s=dict(H=.92,streak=1,core=1,crack=.9)
    for o,p,t0,rt in CL: k=1-float(sm((f-8-(72-t0)*1.2)/16)); o.hide_render=k<=.03; o.scale=(k,)*3
    for i,(o,*_) in enumerate(PL): k=1-.0*u; o.hide_render=i%5!=0 and f>70
    for i,(o,t0) in enumerate(FB): o.hide_render=f>14+i*.7
    if f>62: flow((f%40)/40,s,sp)
    else:
        for o,*_ in lanes: o.hide_render=True if o.location.x>-1.9 else o.hide_render
