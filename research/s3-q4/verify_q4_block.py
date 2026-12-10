#!/usr/bin/env python3
"""Single-block independent finite-sieve output validator for parallel CI."""
from pathlib import Path
import re,sys
from audit_q4 import BLOCKS,PRIMES


def check(block):
    lo,hi,expected_mod,expected_prim=BLOCKS[block]
    here=Path(__file__).resolve().parent
    for source,name in [('trie',f'q4_{block}.log'),('direct',f'q4_ind_{block}.log')]:
        txt=(here/name).read_text()
        valid=[x for x in txt.splitlines() if x.startswith('RESULT B=') or x.startswith('INDEPENDENT RESULT B=')]
        assert len(valid)==1,(source,block)
        d={key:int(n) for key,n in re.findall(r'([A-Za-z_]+)=(\d+)',valid[0])}
        expected={'B':hi,'bstart':lo,'bend':hi,'A':54,
                  'terminal_pairs':expected_mod,'gcd_primitive':expected_prim,'rational_nonbranch':0}
        for key,n in expected.items():assert d[key]==n,(source,block,key,d[key],n)
        assert 'NONBRANCH' not in txt
        if source=='trie':
            assert [int(x) for x in next(x for x in txt.splitlines() if x.startswith('primes:')).split(':')[1].split()]==PRIMES
    print('PASS certified block',block+1,lo,hi,expected_mod,expected_prim,0)

if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('Usage: verify_q4_block.py 0|1|2|3')
    k=int(sys.argv[1]);assert k in range(4)
    check(k)