"""Exact finite checks of the worked examples (not proofs of the general claims)."""
from itertools import product

checks = 0
for p in (2, 3, 5):
    for s in range(1, 5):
        modulus = p**s
        for m in range(1, s+3):
            target = p**min(m,s)
            # W_m(F_p) = Z/p^m; comparison = reduction of the integer class.
            residues = {x % target for x in range(p**m)}
            kernel_size = sum(x % target == 0 for x in range(p**m))
            assert len(residues) == target
            assert kernel_size == p**max(m-s,0)
            if m >= 2:
                criterion = all(c % p == 0 for c in range(modulus)
                                if (p**(m-1)*c) % modulus == 0)
                assert criterion == (kernel_size == 1) == (m <= s)
            checks += 1
for p in (2, 3, 5, 7):
    target = set(product(range(p), repeat=2))  # F_p[T]/(T^2)
    image = {(a,0) for a,b in product(range(p), repeat=2)}
    assert image < target and (0,1) not in image
    checks += 1
assert [a for a in range(9) if a % 3 == 2 and a*a % 9 == 1] == [8]
assert (8+3*8) % 9 == 5 and ((5-8)//3) % 3 == 2
print(f"{checks+2} exact finite checks passed")
