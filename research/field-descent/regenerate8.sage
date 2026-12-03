# From this directory run sage regenerate8.sage with the pinned upstream checkout.
load('QC_bielliptic/qc_g2_bielliptic.sage')
proof.all(True)
R = PolynomialRing(QQ, 'r')
r = R.gen()
def projected(coeffs, offset, step):
    f = sum(a*r**(2*i) for i,a in enumerate(coeffs))
    rat, other = quadratic_chabauty_bielliptic(f,17,30,omega_info=True,up_to_auto=True)
    known = set()
    residues = set()
    negative = 0
    for group in rat:
        for X,Y,Z in group:
            if Z:
                known.add(offset+step*(QQ(X)/Z)**2)
    for group in other:
        for X,Y,Z in group:
            assert Z != 0
            t = offset+step*(X/Z)**2
            assert t.precision_absolute() >= 9
            if t.valuation() < 0:
                negative += 1
            else:
                residues.add(ZZ(t.lift()) % 17**9)
    print(len(rat),known,len(residues),negative)
    return known,residues,negative

A = projected([-15435,-31773,24168,23040],1575,960)
B = projected([-22607130,810446,-8398,26],0,15)
assert A[2] == 0 and A[1].isdisjoint(B[1])
assert A[0].union(B[0]) == {735,2535,5415}
print('Seed 8 representative checked')
