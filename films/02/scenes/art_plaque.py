# frames 0..39: loop of blood squeezing past a finished plaque
exec(open(f'{HERE}/scenes/_artery.py').read()); sp=cells(120)
def frame(f): s=dict(H=.92,streak=1.,core=1.); setart(s); flow((f%40)/40,s,sp); view()
