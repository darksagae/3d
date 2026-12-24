"""run once after anchors.py: lobar pointers moved to the middle of the solid (red) part"""
import json,os
p=os.path.dirname(os.path.abspath(__file__))+'/anch_lobar.json'; d=json.load(open(p))
for k in ('Solid lung','Right middle and lower lobes','White on the X-ray'): d['uv'][k]=[[.30,.645] for _ in d['frames']]
json.dump(d,open(p,'w'))
