"""Exact S3 and Galois actions on surviving nonbranch covering paths."""
from functools import reduce
from math import prod
from operator import xor

from auxiliary_places import OddPlace


def conjugate_matrix(d, basis):
    from finish import p, field, v, x
    from classes import primes
    n = len(basis)
    rows = {}
    for q in primes(1000):
        if q == 2 or d % q == 0:
            continue
        root = next((r for r in range(q) if (r*r-d)%q == 0), None)
        if root is None:
            continue
        place = OddPlace(d,q,root)
        before = [place.code(z) for z in basis]
        after = [place.code((a,-b)) for a,b in basis]
        if any(bit % 2 for bit in before + after):
            continue
        source = sum((bit//2)<<i for i,bit in enumerate(before))
        target = sum((bit//2)<<i for i,bit in enumerate(after))
        while source:
            i = source.bit_length()-1
            if i not in rows:
                rows[i] = (source,target)
                break
            u,b = rows[i]
            source ^= u
            target ^= b
        else:
            assert target == 0
        if len(rows) == n:
            break
    assert len(rows) == n
    # Solve n independent binary systems with n target columns packed in integers.
    solved = []
    for i in range(n):
        row,rhs = rows[i]
        for j in range(i):
            if row >> j & 1:
                rhs ^= solved[j]
        solved.append(rhs)
    masks = [sum(((solved[j]>>i)&1)<<j for j in range(n)) for i in range(n)]
    K = field(d)
    gens = [p.Mod(p(str(a))+p(str(b))*v,v*v-d) for a,b in basis]
    for (a,b),mask in zip(basis,masks):
        conjugate = p.Mod(p(str(a))-p(str(b))*v,v*v-d)
        reconstructed = prod(g for j,g in enumerate(gens) if mask >> j & 1)
        assert len(p.nfroots(K,x*x-conjugate/reconstructed)) == 2
    return masks


def orbit_sizes(key, basis, path_list):
    from finish import p, field, v, x, forms
    s,d,c = key
    K = field(d)
    # The torsion S-unit is last; verify the representative of -1.
    sign = 0 if len(p.nfroots(K,x*x+1)) == 2 else 1 << (len(basis)-1)
    a,b = basis[-1]
    sign_element = p.Mod(p(str(a))+p(str(b))*v,v*v-d) if sign else 1
    assert len(p.nfroots(K,x*x+sign_element)) == 2
    conjugate = conjugate_matrix(d,basis)
    def gal(z):
        return tuple(reduce(xor,(h for i,h in enumerate(conjugate) if k >> i & 1),0) for k in z)
    def normalize(values):
        return tuple(k^values[-1] for k in values)
    def rot(z):
        a,b,c,d,e,f = z
        return normalize((f,d^sign,b,c,a^sign,e))
    def reflect(z):
        a,b,c,d,e,f = z
        return normalize((b,a,f,e,d,c))

    # Check the signed substitutions independently on integral linear forms.
    f = forms(s)
    for i,(a,b) in enumerate(f):
        j = (5,3,1,2,0,4)[i]
        t = -1 if i in (1,4) else 1
        assert (-b,a+b) == tuple(t*k for k in f[j])  # (B,B-A)
        j = (1,0,5,4,3,2)[i]
        assert (-a,a+b) == tuple(-k for k in f[j])   # (B-A,B)
    paths = {tuple(z)+(0,) for z in path_list}
    six, twelve = set(),set()
    for z in paths:
        rz = rot(z)
        assert rot(rot(rz)) == z and reflect(reflect(z)) == z and gal(gal(z)) == z
        orbit = {z,rz,rot(rz)}
        orbit |= {reflect(t) for t in orbit}
        joint = orbit | {gal(t) for t in orbit}
        assert joint.issubset(paths)
        six.add(tuple(sorted(orbit)))
        twelve.add(tuple(sorted(joint)))
    assert sum(map(len,six)) == sum(map(len,twelve)) == len(paths)
    return sorted(map(len,six)), sorted(map(len,twelve))
