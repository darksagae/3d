import json,os,subprocess
A=list(range(40)); m=lambda key,obj,pref,frames=A,filter='',tol=.12,see=True,rad=.009:dict(rad=rad,key=key,name=key,obj=obj,pref=pref,frames=frames,filter=filter,tol=tol,see=see)
S={'four':(864,[m('Septum',['wall*'],[.53,.56],filter='cap'),m('Thick left wall',['wall*'],[.775,.56],filter='cap'),m('Thin right wall',['wall*'],[.262,.685],filter='cap',rad=.005),m('Right atrium',['wall*'],[.27,.40],filter='endo',tol=.3),m('Left atrium',['wall*'],[.46,.26],filter='endo',tol=.3),m('Right ventricle',['wall*'],[.36,.68],filter='endo',tol=.3),m('Left ventricle',['wall*'],[.60,.60],filter='endo',tol=.3)]),
'right':(1536,[m('Right atrium',['wall*'],[.25,.28],filter='endo',tol=.3),m('Tricuspid valve',['FMA7234*'],[.385,.46],filter='leaf',tol=.25,rad=.006),m('Right ventricle',['wall*'],[.42,.72],filter='endo',tol=.3),m('Chordae tendineae',['FMA7234*'],[.44,.60],filter='chord',tol=.25,rad=.003),m('Papillary muscle',['FMA7260*','FMA7261*','FMA7262*'],[.60,.80],tol=.25)]),
'left':(1536,[m('Left atrium',['wall*'],[.27,.16],filter='endo',tol=.3),m('Mitral valve',['FMA7235*'],[.39,.36],filter='leaf',tol=.25,rad=.006),m('Left ventricle',['wall*'],[.45,.72],filter='endo',tol=.3),m('Papillary muscle',['FMA7266*','FMA7262*','FMA7261*'],[.69,.65],tol=.25),m('Left ventricle wall',['wall*'],[.71,.46],filter='cap')]),
'aov':(1536,[m('Three cusps',['aov'],[.34,.50],tol=.35),m('Coronary artery opening',['os','os.*'],[.735,.45],tol=.3)]),
'ext':(864,[m('Apex',['wall*'],[.71,.85],tol=.25)]),
'orbit':(864,[m('Aorta',['FMA3768*'],[.44,.12],list(range(16,54,2)),tol=.25),m('Pulmonary artery',['FMA66326*'],[.45,.32],list(range(44,76,2)),tol=.25),m('Pulmonary veins',['FMA66643*'],[.27,.62],list(range(88,130,2)),tol=.25)]),
'glass':(864,[m('Pulmonary valve',['puv'],[.53,.44],see=False),m('Aorta',['FMA3768*'],[.45,.13],see=False)]),
'cond':(864,[m('Sinoatrial node',['bsa'],[.285,.338],list(range(72)),see=False),m('Atrioventricular node',['bav'],[.375,.63],list(range(72)),see=False),m('Bundle of His',['whis*'],[.44,.64],list(range(72)),see=False),m('Purkinje fibres',['wp*'],[.70,.79],list(range(72)),see=False)]),
'cor':(1536,[m('Left anterior descending',['lad0'],[.655,.52],list(range(0,120,2)),tol=.25,rad=.004)])}
import sys
for s,(h,sp) in S.items():
    if len(sys.argv)>1 and s not in sys.argv[1:]: continue
    e=dict(os.environ,ANCH=json.dumps(sp)); 
    r=subprocess.run(['python3','/home/claude/s3d/heartfilm.py',s,'0',f'/home/claude/real/hf/anch_{s}.json','1','864',str(h)],env=e,capture_output=True,text=True); print('==',s); print('\n'.join(l for l in (r.stdout+r.stderr).splitlines() if 'ANCHOR' in l or 'Error' in l or 'line' in l),flush=True)
