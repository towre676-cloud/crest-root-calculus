"""Exact order-six residue-disc screen for the pinned two-character frontier."""
import argparse
import gzip
import hashlib
import json
from math import isqrt
from pathlib import Path

REGISTER_SHA = "ea0bc1df3a359e50aed1051d8baccff8c049f05da401eabc676007d20a8ec2dc"
BASELINE_CLOSED = {(12, -3, -1), (7, -7, -7)}
PASS_VII_CLOSED = {
    (3, 2, 1), (3, 2, -2), (5, 2, -2),
    (7, 13, 1), (3, 13, 1), (5, 13, -13),
}


def is_prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def first_prime(s, d, c):
    bad = 6 * c * s * (s - 1) * (s - 2) * (s + 1) * (2*s - 1) * (s*s - s + 1)
    return next(p for p in range(7, 1000, 6)
                if is_prime(p) and bad % p and pow(d, (p - 1)//2, p) == p - 1)


def order_six_discs(s, d, c, p):
    # Check the actual fractional-linear action modulo p^2 for every child.
    modulus = p*p
    roots = [a for a in range(p) if (a*a - a + 1) % p == 0]
    assert len(roots) == 2
    result = []
    for root in roots:
        value = (-c * (s*s - s + 1)**3) % p
        assert value and pow(value, (p*p-1)//2, p) == 1
        cells = {(root + p*a, p*b) for a in range(p) for b in range(p)}
        unseen = set(cells)
        counts = {1: 0, 3: 0, 6: 0}
        while unseen:
            start = min(unseen)
            orbit = []
            z = start
            while z not in orbit:
                orbit.append(z)
                a, b = z
                # 1/(1-conj(z)), in the basis 1,sqrt(d).
                den = ((1 - a)**2 - d*b*b) % modulus
                inv = pow(den, -1, modulus)
                z = ((1-a)*inv % modulus, -b*inv % modulus)
                assert z in cells
            assert z == start and set(orbit) <= unseen
            assert len(orbit) == (6 if start[1] else 1 if (start[0]**2-start[0]+1)%modulus == 0 else 3)
            counts[len(orbit)] += 1
            unseen.difference_update(orbit)
        assert counts == {1: 1, 3: (p-1)//3, 6: p*(p-1)//6}
        result.append([root, counts[1], counts[3], counts[6]])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("targets", type=Path)
    parser.add_argument("--inventory", type=Path, default=Path(__file__).with_name("source_lists.json"),
                        help="Certified census overlay containing remaining_two_character_targets")
    args = parser.parse_args()
    blob = args.targets.read_bytes()
    assert hashlib.sha256(blob).hexdigest() == REGISTER_SHA
    keys = {tuple(r["key"]) for r in json.loads(gzip.decompress(blob)) if not r["complete"]}
    assert len(keys) == 29 and BASELINE_CLOSED | PASS_VII_CLOSED <= keys
    inventory = json.loads(args.inventory.read_text())
    remaining = sorted(tuple(k) for k in inventory["remaining_two_character_targets"])
    assert len(set(remaining)) == len(remaining)
    assert set(remaining) <= keys - BASELINE_CLOSED - PASS_VII_CLOSED
    for s, d, c in remaining:
        if d == -3:
            print(s, d, c, "inert primes split in Q(sqrt(-3)) unavailable")
            continue
        p = first_prime(s, d, c)
        checks = order_six_discs(s, d, c, p)
        print(s, d, c, "p", p, "root/1-cycles/3-cycles/6-cycles", checks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
