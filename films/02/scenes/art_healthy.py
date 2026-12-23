# frames 0..39: loop of blood in a healthy artery
exec(open(f'{HERE}/scenes/_artery.py').read()); sp=cells(120)
def frame(f): s=dict(H=0.,streak=0.,core=0.); setart(s); flow((f%40)/40,s,sp); view()
