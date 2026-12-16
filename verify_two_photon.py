"""Exact rational checks for the Laguerre estimate in Sec. S3.

The computation checks the initial values, the endpoint of the finite
calculation, and several recurrence steps. Lemma S2 proves monotonicity
for all indices, which is what extends the estimate to the entire tail.
"""

from fractions import Fraction as F
from math import comb, factorial


def laguerre_at_two(k):
    return sum(F(comb(k, j) * (-2) ** j, factorial(j)) for j in range(k + 1))


def main():
    if not __debug__:
        raise RuntimeError("Run without the -O flag to enable exact checks.")
    # Compute directly from the defining polynomial, independently of the recurrence.
    u = [laguerre_at_two(k) for k in range(10)]
    assert u[:3] == [1, -1, -1]
    assert u[3:9] == [F(-1, 3), F(1, 3), F(11, 15), F(37, 45), F(209, 315), F(113, 315)]
    v = {k: k * (u[k] - u[k - 1]) - u[k] for k in range(1, 10)}
    b = {k: u[k] ** 2 + v[k] ** 2 / (2 * k - 1) for k in v}
    for k in range(1, 9):
        assert (k + 1) * u[k + 1] == k * u[k] + v[k]
        assert (k + 1) * v[k + 1] == k * v[k] - (2 * k + 1) * u[k]
        assert b[k] - b[k + 1] == 2 * v[k] ** 2 / ((2 * k - 1) * (2 * k + 1))
    assert v[8] == F(-881, 315)
    assert b[8] < F(2, 3) < u[6] ** 2
    assert all(abs(u[k]) < u[6] for k in (3, 4, 5, 7))
    assert 2 / (1 - u[6]) == F(45, 4)
    print(f"L_6(2) = {u[6]}")
    print(f"B_8 = {b[8]} < 2/3 < (37/45)^2")
    print("Exact checks passed for the finite calculation in Lemma S2.")


if __name__ == "__main__":
    main()
