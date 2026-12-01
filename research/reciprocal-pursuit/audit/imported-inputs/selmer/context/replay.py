"""Run the Gaussian quintic companion. All generated working models stay in --work."""
import argparse
import os
import subprocess
import sys
from pathlib import Path
from shutil import copyfile
from zipfile import ZipFile
import json

root=Path(__file__).resolve().parent
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('stage',nargs='?',choices=['quick','line','v1','fields','pair','pair-check','controls','all'],default='quick')
ap.add_argument('--work',type=Path,default=root/'work')
args=ap.parse_args()
work=args.work.resolve()
base=work/'gaussian-quintic-rank-obstruction'
e,m=base/'em79',base/'em78'
env={**os.environ,'PYTHONHASHSEED':'0','PYTHONUNBUFFERED':'1','OPENBLAS_NUM_THREADS':'1'}
def run(script,cwd,*params,**extra):
    subprocess.run([sys.executable,str(script),*params],cwd=cwd,env={**env,**extra},check=True)
def unpack(file,target):
    with ZipFile(root/'inputs'/file) as archive:archive.extractall(target)
def read(path):return json.loads(path.read_bytes())
def canonical_lift(value):
    return {**value,'survivors':sorted(value['survivors'],key=lambda s:(s['v'],s['rep'],s['m']))}

run(root/'verify_result.py',root)
if args.stage=='quick':sys.exit(0)
if not (e/'fchab.py').exists():unpack('gaussian-quintic-em74-77-complete.zip',work)
if args.stage in ('line','all'):
    run(root/'w_line.py',e)
    assert read(e/'w-line.json')==read(root/'receipts/w-line.json')
if args.stage in ('fields','all'):
    run(root/'w_class_certificate.py',e,'wdesc.json','w-class-generated.json')
    run(root/'w_descent.py',e,W_CLASS_CERT=str(e/'w-class-generated.json'))
    run(root/'rational_field.py',m)
    run(root/'rational_descent.py',m)
if args.stage in ('pair','all'):
    run(root/'w_classes.py',e)
    run(root/'w_quadrics.py',e)
    ref=read(e/'w-pairing-input.json')
    assert len(ref['selmer_column_masks'])==3 and len(ref['quotient_basis'])==2
    if read(e/'w-two-quadrics.json')!=read(root/'receipts/w-two-quadrics.json'):
        raise ValueError('Match the generated Selmer basis to the recorded field presentation before attaching the conic points.')
    for k in ('2','4','6'):
        name='w-conic-'+k+'.json'
        copyfile(root/'receipts'/name,e/name)
    run(root/'w_binary.py',e,'2')
    run(root/'w_binary.py',e,'4')
    run(root/'w_integral_quartic.py',e,'6')
    for k in ('6','4'):
        if k=='4':run(root/'w_integral_quartic.py',e,k)
        run(root/'w_normalize.py',e,'2','4','6')
        run(root/'w_brauer.py',e,k)
        run(root/'w_local_pair.py',e)
        run(root/'w_check_witnesses.py',e)
        assert read(e/'w-pairing.json')['partial_product']==1
if args.stage=='pair-check':
    checkdir=work/'check-pairing'
    checkdir.mkdir(exist_ok=True)
    for name in ('wdesc.json','selmer.gp'):copyfile(e/name,checkdir/name)
    copyfile(root/'receipts/w-pairing-input.json',checkdir/'w-pairing-input.json')
    for folder in [root/'receipts',root/'receipts/alternate']:
        for name in ['w-common-quartics.json','w-brauer.json','w-pairing.json']:copyfile(folder/name,checkdir/name)
        run(root/'w_check_witnesses.py',checkdir)
if args.stage in ('v1','all'):
    copyfile(root/'receipts/v1-new.json',e/'v1-new.json')
    env1={'LIB':'v1lib.py','TW':'v1-new.json','TAG':'v1'}
    run(root/'v1_rank.py',e)
    run(root/'write_seed.py',e,**env1)
    run(e/'fsat.py',e,'2',**env1)
    env1.update(TAG='v1s',SATGA='fsat2_v1.json',PREC='40',MAXLEV='5')
    for script in [e/'fchab.py',root/'odd_saturation.py',root/'first_digit.py',root/'second_digit.py']:
        run(script,e,**env1)
    cert=read(e/'first_digit_v1s.json')
    assert cert['counts']==read(root/'receipts/first_digit_v1s.json')['counts']
    assert sum(z['rank']==6 and z['equal_blocks'] for z in cert['survivors'])==1952
    exceptions=read(e/'second_digit_v1s.json')
    assert len(exceptions)==84
    last=[z for z in exceptions if z['roots_mod_p']]
    assert len(last)==4 and all(set(z['class'][:2])=={'105','314'} and z['rank']==6 for z in last)
if args.stage in ('controls','all'):
    prior=work/'prior'
    if not (prior/'verify.py').exists():unpack('Gaussian-Quintic-Replay.zip',prior)
    run(prior/'verify.py',prior)
    for label,tw in [('d1','1'),('v2','v2')]:
        ev=dict(LIB=label+'lib.py',TW='twistpts_delta='+tw+'.json',TAG=label+'s',SATGA='fsat2_'+label+'.json',PREC='40',MAXLEV='5')
        for script in ('fchab.py','fchab_lift.py'):run(e/script,e,**ev)
        file='fchab_lift_'+label+'s.json'
        with ZipFile(root/'inputs/gaussian-quintic-em74-77-complete.zip') as archive:
            initial=json.loads(archive.read('gaussian-quintic-rank-obstruction/em79/'+file))
        assert canonical_lift(read(e/file))==canonical_lift(initial)==canonical_lift(read(root/'receipts'/file))
print('Completed',args.stage,flush=True)
