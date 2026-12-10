"""Positive controls and direct small-height point enumeration for factor sieve."""
from pathlib import Path
import subprocess,re,math,tempfile
ROOT=Path(__file__).resolve().parent
SIEVE=ROOT/'sieve'

def run_case(A,B,m,roots,selected):
    with tempfile.TemporaryDirectory() as td:
        t=Path(td)/'cases.txt';t.write_text(str(A)+'\n')
        cmd=[str(SIEVE),str(B),str(t),str(m),*map(str,roots),'0','1',str(selected)]
        x=subprocess.run(cmd,check=True,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        pts={(int(a),int(b)) for a,b in re.findall(r'^NONBRANCH A='+str(A)+r' a=(\d+) b=(\d+)',x.stdout,re.M)}
        return pts

def direct_points(A,B,m,roots):
    out=set()
    g=[math.gcd(m,r) for r in roots]
    for b in range(1,B+1):
        for a in range(1,b+1):
            if math.gcd(a,b)!=1 or m*a==roots[2]*b:continue
            N=math.prod(((m//gg)*a)**2-((r//gg)*b)**2 for r,gg in zip(roots,g))
            if N%A:continue
            k=N//A
            if k>=0 and math.isqrt(k)**2==k:out.add((a,b))
    return out

def main():
    if not SIEVE.exists():raise SystemExit('Compile: g++ -std=c++17 -O3 squareclass_factor_sieve.cpp -o sieve')
    controls=[(6,100,3,[6,5,1],1),(1,100,15,[60,35,3],1),(1,100,42,[154,105,6],0)]
    for A,B,m,roots,pair in controls:
        observed=run_case(A,B,m,roots,pair)
        direct=direct_points(A,B,m,roots)
        assert direct==observed,(A,m,observed,direct)
        assert (1,1) in observed
        print(f'PASS positive-control A={A},m={m}, roots={roots}; exact points={sorted(observed)}')
    assert (3*3-6*6)*(3*3-5*5)*(3*3-1*1)==3456
    assert 6*3456==144**2
    print('PASS direct independent finite-height search catches nonbranch A=6 and universal A=1 points')

if __name__=='__main__':main()
