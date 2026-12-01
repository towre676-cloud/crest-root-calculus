"""Replay the new exact mathematics and the selected recovered certificates."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = [
    ('Pinned reciprocal source and 18-point proof', 'audit/verify_reciprocal_audit.py'),
    ('Rank-one, CM rank-two, and general height-matrix checks', 'research/verify_height_extension.py'),
    ('Closure-safe moduli certificate and genus-nine example', 'certificates/moduli_certificate.py'),
    ('Three Gaussian points and eight independent classes', 'reconciliation/gaussian-latest/rank/verify_rank_three.py'),
    ('Independent Gaussian height and saturation audit', 'audit/verify_recovered_gaussian.py'),
    ('Every Dickson exponent over five fields', 'reconciliation/descent-latest/dickson_points/verify_dickson_fields.py'),
    ('Prym endomorphism certificates', 'reconciliation/descent-latest/prym_heights/verify_dickson_pryms.py'),
]


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled; do not use -O or -OO.')
    outcomes=[]
    logs=[]
    for title, relative in CHECKS:
        path=ROOT/relative
        result=subprocess.run([sys.executable,'-B','-E',str(path)],cwd=path.parent,
                              capture_output=True,text=True)
        logs.append(f'### {title}\n$ python -B {relative}\n{result.stdout}{result.stderr}')
        outcome={'name':title,'script':relative,'exit_code':result.returncode,
                 'script_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
                 'status':'passed' if result.returncode==0 else 'failed'}
        outcomes.append(outcome)
        print(f'{outcome["status"].upper()}: {title}',flush=True)
        if result.returncode:
            (ROOT/'replay-output.txt').write_text('\n\n'.join(logs))
            raise SystemExit(result.returncode)
    report={'schema_version':1,'status':'passed','groups':outcomes,
            'height_one_strict_ceiling':'1537/1000',
            'height_cm_plane_strict_ceiling':'1711/1000',
            'field_with_certified_rank_two':'Q(zeta_24)',
            'new_moduli_example_genus':9,
            'new_moduli_height_bound':'10^(10^12)*210^24',
            'fresh_full_pari_reconstruction':False,
            'imported_inputs':['Prior unconditional Selmer upper bound three',
                               'Gaussian bad-place minimality and Tamagawa-one rows',
                               'Preceding complete Gaussian source partition and localization',
                               'Standard arithmetic-height and elliptic-curve theorems',
                               'Fan-von Kaenel Corollary 8.4 for the Q-rational moduli example'],
            'new_point_count_over_Q_zeta24':None,
            'universal_termination_proved':False}
    (ROOT/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (ROOT/'replay-output.txt').write_text('\n\n'.join(logs))
    print('All seven exact replay groups passed. The arbitrary-curve existence theorem remains open.')


if __name__=='__main__':main()
