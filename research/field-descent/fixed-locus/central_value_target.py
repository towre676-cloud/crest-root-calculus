"""Rigorous central L-values and three complete normalized quadratic-field lists.

Run with Python, cypari2, python-flint and assertions enabled. The positional
directory may be supplied for a separate checkout of research/field-descent.
"""
import argparse
from functools import lru_cache, reduce
from itertools import combinations
from math import prod
from operator import xor
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from replay_auxiliary import prepare

from flint import arb, ctx

# Global minimal a-invariants, conductor, cutoff and conservative strict bounds
# for L(E,1). Endpoints are given as integers divided by 100.
CERTIFICATES = {
    (0, 1, 0, -9955914038509520033, 12064315859833573323957408063):
        (16935992673600, 9824641, 1060, 1222),
    (0, 1, 0, -414142146241633, -2968540859463658955137):
        (16935992673600, 9824641, 355, 517),
    (1, 1, 1, -40233744590813, -90226657280971117969):
        (17623637850, 359183, 97, 99),
    (0, -1, 0, -3628549913728336, 80564074953820066767040):
        (359958159120, 1623286, 197, 201),
}
TARGETS = {
    (13, -7, -10): (96, 6, ['-1/25', '-12/143', '-12/157', '-13/157', '-13/168']),
    (15, 5, 1): (12, 12, ['-1/14', '-1/15', '-1/29', '-14/195', '-14/211', '-15/211', '-15/224', '0']),
    (16, 2, 1): (6, 12, ['-1/15', '-1/16', '-1/31', '-15/224', '-15/241', '-16/241', '-16/255', '0']),
}


def certify_l_value(pari, invariants):
    conductor, cutoff, lower, upper = CERTIFICATES[invariants]
    E = pari.ellinit(invariants)
    assert int(pari.ellglobalred(E)[0]) == conductor and int(pari.ellrootno(E)) == 1
    ctx.prec = 96
    r = (-2*arb.pi()/arb(conductor).sqrt()).exp()
    coefficients = pari.ellan(E, cutoff)
    partial = arb(0)
    for n in range(cutoff, 0, -1):
        partial = partial*r + arb(int(coefficients[n-1]))/n
    partial *= 2*r
    # |a_n| <= tau(n)*sqrt(n) <= 2*n, including bad Euler factors.
    tail = 4*r**(cutoff+1)/(1-r)
    assert 100*(partial-tail) > lower and 100*(partial+tail) < upper
    print("rank zero", invariants, "N", conductor, "M", cutoff,
          "partial", partial, "tail", tail, flush=True)
    return True


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("field_descent", type=Path, nargs="?", default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    folder = args.field_descent.resolve()
    with TemporaryDirectory() as directory:
        prepare(folder,Path(directory))
        verify()


def verify():
    import scan
    from finish import finish, quintic
    from independent import check
    p = scan.p
    p.allocatemem(500_000_000, 2_000_000_000, silent=True)
    certified = {a for a in CERTIFICATES if certify_l_value(p, a)}

    @lru_cache(None)
    def rank_flags(s, ix, r, d):
        E, _, _ = scan.elliptic(s, ix, r)
        twist = p.elltwist(E, d if d % 4 == 1 else 4*d)
        old = scan.rankdata(s, ix, r, d)
        flags = [known or tuple(map(int,p.ellminimalmodel(curve)[:5])) in certified
                 for known, curve in zip(old,(E,twist))]
        return int(flags[0]) + 2*int(flags[1])

    for key, (old_count, total, expected_x) in TARGETS.items():
        s, d, c = key
        row = scan.scan(key)
        check(row)
        finish(row)
        assert len(row["unresolved"]) == old_count
        basis = [p.Mod(p(z), scan.v**2-d) for z in row["basis"]]

        @lru_cache(None)
        def rational_class(mask):
            elem = prod((basis[j] for j in scan.bits(mask)), start=p(1))
            return scan.rational(elem,d)

        for i in row["unresolved"]:
            rec = row["records"][i]
            masks = tuple(rec["path"])+(0,)
            options = []
            for ix in combinations(range(6),4):
                r = rational_class(reduce(xor,(masks[j] for j in ix)))
                if r is None:
                    continue
                flag = rank_flags(s,ix,r,d)
                if flag:
                    options.append((ix,r,flag))
            rec["options"] = options
        finish(row)
        assert row["complete"] and not row["missing_twists"] and not row["unresolved"]
        assert row["finite_x"] == expected_x
        K = scan.field(d)
        x = p("x")
        f = p.Polrev(quintic(s,c))
        count = 1
        for xx in expected_x:
            zz = p.subst(f,x,p(xx))
            count += len(p.nfroots(K,x*x-zz))
        assert count == total
        print("complete",key,"paths",len(row["records"]),"upgraded from",old_count,
              "projective total",count,"finite x",expected_x,flush=True)


if __name__ == "__main__":
    main()
