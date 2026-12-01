"""Certify the 2-primary S-class input in the supplied W descent. Cypari2 + PARI."""
import argparse, json
from pathlib import Path
from cypari2 import Pari

p=Pari()
p.allocatemem(1_200_000_000,silent=True)
p.set_real_precision(68)
S=[2,3,5,7,11,13,17,19,23,151]
H='x^15 - 5*x^14 - 5*x^13 + 60*x^12 - 38*x^11 - 259*x^10 + 366*x^9 + 392*x^8 - 1094*x^7 + 360*x^6 + 1330*x^5 - 1906*x^4 - 357*x^3 + 2247*x^2 - 314*x - 929'


def add(rows, num):
    while num:
        key=num.bit_length()-1
        if key not in rows:
            rows[key]=num
            return True
        num^=rows[key]
    return False


def chars(F,pr,units):
    return sum((1-int(bool(F.nfislocalpower(pr,u,2))))<<j for j,u in enumerate(units))


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    a=ap.parse_args()
    j=json.loads(a.input.read_text());p('h='+H)
    B=p('bnfinit(h,1)')
    assert B.bnf_get_no()==1 and B.bnfcertify()==1 and B.nf_get_sign()==p('[3,6]')
    U=[p(-1),*B.bnf_get_fu()]
    assert len(U)==9 and B.bnf_get_tu()[0]==2
    rows={};wits=[]
    for q in S[1:]:
        for k,P in enumerate(B.idealprimedec(q)):
            if int(P[0])**int(P[3])%4!=1:continue
            row=chars(B,P,U)
            if add(rows,row):wits.append([q,k,row])
    print('Real-field unit characters',len(rows),wits,flush=True)
    masks=[m for m in range(1<<len(U)) if all((m & row).bit_count()%2==0 for row in rows.values())]
    dyadic=[]
    for m in masks:
        u=p(1)
        for j_,val in enumerate(U):
            if (m>>j_)&1:u*=val
        if all(B.nfislocalpower(P,u,2) or B.nfislocalpower(P,-u,2) for P in B.idealprimedec(2)):
            dyadic.append(m)
    print('Dyadic local kernels intersect odd-prime conditions at masks',dyadic,flush=True)
    assert dyadic==[0,1]
    # F' is the quadratic extension H(i) ramified above 2.
    assert all(pr[2]==1 for pr in B.idealprimedec(2))
    p('fy='+j['FY'])
    p('base=nfinit(fy); P=x^3+('+j['curve'][0]+')*x^2+('+j['curve'][1]+')*x+('+j['curve'][2]+'); P=P*Mod(1,fy); rel=rnfinit(base,P); Hbig=rel.polabs')
    p('ab=polredbest(Hbig); pair=polcompositum(h,x^2+1)[1]')
    print('testing W field isomorphism',flush=True)
    assert p('polisirreducible(Hbig) && poldegree(Hbig)==30') and p('nfisisom(ab, polredbest(pair))!=0')
    print('W field identified with H(i)',flush=True)
    # Independent certificate of mod-2 saturation of the actual S-unit list
    # used by the upstream program, in its original absolute presentation.
    big=p('bnfinit(Hbig,1)')
    PP=[P for q in [2,19,151,3,5,7,11,13,17,23] for P in big.idealprimedec(q)]
    su=big.bnfsunit(PP)
    units=[big.nfbasistoalg(big.bnf_get_tu()[1]),*big.bnf_get_fu(),*su[0]]
    assert big.nf_get_sign()==p('[0,15]') and len(units)==15+len(PP)
    print('Checking support and independence of',len(units),'elements',flush=True)
    # Fundamental units are units, and the S-generators have support in S.
    for u in units:
        factor=big.idealfactor(u)
        assert all(int(pr[0]) in S for pr in factor[0])
    mat={};valrows=[]
    for P in PP:
        row=sum((int(big.idealval(u,P))%2)<<j for j,u in enumerate(units))
        if add(mat,row):valrows.append(row)
    sqrows=[];q=29
    while len(mat)<len(units):
        if q>4000:raise RuntimeError('local independence budget')
        for k,P in enumerate(big.idealprimedec(q)):
            row=chars(big,P,units)
            if add(mat,row):sqrows.append([q,k,str(row)])
            if len(mat)==len(units):break
        q=int(p.nextprime(q+1))
    print('All',len(mat),'S-units independently certified modulo squares',flush=True)
    out={'H':H,'class_number_H':1,'S':S,'unit_character_rank_H':len(rows),'H_character_rows':wits,'after_odd_tests':masks,'after_dyadic_tests':dyadic,
        'degree_W_field':30,'W_is_H_i':True,'W_S_class_odd':True,'S_unit_rank_mod_2':len(mat),
        'valuation_rank':len(valrows),'valuation_basis_rows':list(map(str,valrows)),'residue_character_rows':sqrows}
    a.output.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
