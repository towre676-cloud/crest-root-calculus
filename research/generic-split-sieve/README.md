# Generic split-hyperelliptic factor sieve

This small certificate-producing arithmetic package extends the proven Crest–Root two-factor sieve from its S3 genus-two specialization to **arbitrary smooth, rationally fully split hyperelliptic curves of even degree**.

**Input:** a nonzero integer A, 2g+2 primitive integral linear factors with pairwise nonzero determinants, and a separately *proved* maximum rational-height bound B. **Output:** all nonbranch rational affine points in the box max(|numerator|,positive denominator)<=B, without false exclusions. Branch and infinity points are separate.

**Proof:** [GENERIC_SPLIT_SQUARECLASS_THEOREM.md](GENERIC_SPLIT_SQUARECLASS_THEOREM.md). **Code:** [generic_split_sieve.py](generic_split_sieve.py). **Independent tests:** [test_generic_split_sieve.py](test_generic_split_sieve.py).

```sh
python -m unittest -v test_generic_split_sieve
python generic_split_sieve.py
```

The implementation is pure Python 3.11+, with no dependencies. Its two factor lists each contain O(sqrt(B)) supported-square values for fixed coefficients and bad-prime support, yielding an O(B) pair join instead of a naive O(B^2) rational grid. These bounds are *not uniform over arbitrary curve coefficients*. The module does not prove a height bound, Mordell–Weil rank, or an unrestricted effective Mordell theorem.

A positive control includes A=6 and roots (-6,-5,-1,1,5,6), correctly returning the point (x,y)=(3,144). Source tests also cover 30 randomized even-degree split models, nonmonic primitive factors, every possible factor pair on the positive-control model, and malformed inputs.

**Parent research:** [Crest–Root factorized 350-case proof](https://github.com/towre676-cloud/crest-root-calculus/pull/54), stacked on the three previously reviewed S3 arithmetic PRs. This generic extension is a review-only independent companion. The algorithmic approach is related to traditional 2-cover descent and S-unit methods; originality has not been assessed.
