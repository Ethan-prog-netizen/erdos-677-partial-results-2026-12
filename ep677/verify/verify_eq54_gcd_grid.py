#!/usr/bin/env python3
"""
Standalone exact integer/rational verification of eq. (54) and the Section 6 -> Section 8.3
central-gcd grid bounds used in Theorem G (Erdos_677_Partial_Results.tex).

Zero external dependencies (Python 3 stdlib only, zero floating point).
"""
from fractions import Fraction
from math import comb, isqrt

# Exact centered-polynomial norm bounds H = ||a*F_k(Y) - b*F_k(X)||_1
# F_5(T) = T*(T^2-1)*(T^2-4) = T^5 - 5*T^3 + 4*T => ||F_5||_1 = 1 + 5 + 4 = 10
# F_7(T) = T*(T^2-1)*(T^2-4)*(T^2-9) = T^7 - 14*T^5 + 49*T^3 - 36*T => ||F_7||_1 = 1 + 14 + 49 + 36 = 100
# For k=5: a+b <= 1 + M_5/5 = 1 + 12 = 13 => H <= 13 * 10 = 130 < 2^8
# For k=7: a+b <= 1 + M_7/7 = 1 + 60 = 61 => H <= 61 * 100 = 6100 < 2^13
assert 13 * 10 < (1 << 8)
assert 61 * 100 < (1 << 13)

# Section 8.4 conditional Z = X^2 - 4, G(Z) = Z^7 - 42*Z^5 - 44*Z^4 + 465*Z^3 + 900*Z^2:
# ||G||_1 = 1 + 42 + 44 + 465 + 900 = 1452, a^2 + b^2 <= 1 + 60^2 = 3601 <= 61^2
assert (1 + 42 + 44 + 465 + 900) == 1452
assert (61 * 61) * 1452 < (1 << 23)

# Table rows from Section 8.3 (ell = 1) and Section 8.4 (ell = 2)
ROWS = [
    # (label, k, ell, h, N, s, delta_expected, d0_expected, c0_expected, b0, gamma_frac)
    ("Sec 8.3 k=5 row 1", 5, 1, 8,  100,   16,  15,     2907,     2929,     65536, Fraction(15, 100)),
    ("Sec 8.3 k=5 row 2", 5, 1, 8,  1000,  196, 15,   288351,   288379,   2000000, Fraction(195, 1000)),
    ("Sec 8.3 k=7 row 1", 7, 1, 13, 70,    5,   21,     1606,     1632,     65536, Fraction(6, 100)),
    ("Sec 8.3 k=7 row 2", 7, 1, 13, 448,   54,  56,    24688,    24719,    500000, Fraction(12, 100)),
    ("Sec 8.3 k=7 row 3", 7, 1, 13, 6000,  853, 15, 16458843, 16458882, 133000000, Fraction(1421, 10000)),
    ("Sec 8.4 k=7 cond ", 7, 2, 23, 7453, 2125, 16, 38272878, 38272927, 1 << 28,   Fraction(2851, 10000)),
]


def ceil_div(a: int, b: int) -> int:
    return (a + b - 1) // b


def main():
    print("=== Exact Integer Check of Section 6 / 8.3 / 8.4 eq. (54) Parameters ===")
    for label, k, ell, h, N, s, delta_exp, d0_exp, c0_exp, b0, gamma in ROWS:
        assert N >= k + s
        # Eq. (45):
        # m_0 = N^2 - C(N - ell + 1, 2) - C(k + s - 1, 2)
        # r_0 = C(N, 2) - C(s - 1, 2)
        # Delta = ell * N - C(ell, 2) - k * s - k * (k - 3) // 2
        m0 = N * N - comb(N - ell + 1, 2) - comb(k + s - 1, 2)
        r0 = comb(N, 2) - comb(s - 1, 2)
        delta = ell * N - comb(ell, 2) - k * s - (k * (k - 3)) // 2
        assert m0 - r0 == delta, f"{label}: m0 - r0 != delta"
        assert delta == delta_exp and delta > 0, f"{label}: delta {delta} != {delta_exp}"

        # Box count condition: B^Delta >= (2H + 1)^r0; since 2H + 1 <= 2^(h+1), B = 2^d0 suffices
        d0 = ceil_div((h + 1) * r0, delta)
        assert d0 == d0_exp, f"{label}: d0 {d0} != {d0_exp}"
        assert d0 * delta >= (h + 1) * r0

        # Norm bound C = N^2 * B * H < 2^(d0 + h + floor(log2(N^2)) + 1) = 2^c0
        n2_bits = (N * N).bit_length() - 1  # floor(log2(N^2))
        c0 = d0 + h + n2_bits + 1
        assert c0 == c0_exp, f"{label}: c0 {c0} != {c0_exp}"
        assert N * N < (1 << (n2_bits + 1))

        # Eq. (54) part 1: 1 + h*N + k*c0 < b0  (guarantees X >= 2^b0 > 1 + H^N * C^k)
        lhs1 = 1 + h * N + k * c0
        assert lhs1 < b0, f"{label}: 1 + h*N + k*c0 = {lhs1} >= b0 = {b0}"

        # Eq. (54) part 2: (s - gamma*N) * b0 > c0 + 3*N  (guarantees g^N >= X^s / (C * 8^N) >= X^(gamma*N))
        lhs2 = (s - gamma * N) * b0
        rhs2 = c0 + 3 * N
        assert lhs2 > rhs2, f"{label}: (s - gamma*N)*b0 = {lhs2} <= c0 + 3*N = {rhs2}"

        margin1 = b0 - lhs1
        margin2 = float(lhs2 - rhs2)
        print(
            f"[PASS] {label}: Delta={delta}, d0={d0}, c0={c0}, "
            f"1+hN+kc0={lhs1} < b0={b0} (margin {margin1}), "
            f"(s-gN)b0 - (c0+3N) = {margin2:.2f} > 0"
        )

    print("ALL 6/6 EQ. (54) EXACT INTEGER CHECKS PASSED.")


if __name__ == "__main__":
    main()
