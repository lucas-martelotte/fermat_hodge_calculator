from src.diagonal_variety import EvenDimensionalDiagonalVariety
from ..hodge_cycle_factory import AlgebraicPrimePrimitiveHodgeCycle
from ..complete_intersection_factory import CompleteIntersection
from ..hodge_cycle_factory import HodgeCycleFactory
from src.utils.sage_imports import prod, PolynomialQuotientRingElement
from ..complete_intersection_factory import CompleteIntersectionFactory
from itertools import product as iterprod
from src.utils.auxiliary import get_pairings
from math import gcd


class OrdinaryTypeNNN2Factory(CompleteIntersectionFactory):
    def __init__(
        self,
        variety: EvenDimensionalDiagonalVariety,
        base_permutation: list[int],
        zeta8: PolynomialQuotientRingElement,
    ):
        """
        This represents the cycle given by equations

        x0^4 + x1^4 + zeta4 * (x2^4 + x3^4) = 0
        x0 * x1 - zeta8 * x2 * x3 = 0

        where
        x0 = xs[perm[0]]**(m0 // 8)
        x1 = xs[perm[1]]**(m1 // 8)
        x2 = xs[perm[2]]**(m2 // 8)
        x3 = xs[perm[3]]**(m3 // 8)
        """
        assert variety.dimension == 2  # Only defined for surfaces
        self.base_permutation = base_permutation
        xs, ms = variety.polynomial_variables, variety.exps
        p = base_permutation
        m0, m1, m2, m3 = ms[p[0]], ms[p[1]], ms[p[2]], ms[p[3]]
        assert m0 % 8 == 0 and m1 % 8 == 0 and m2 % 8 == 0 and m3 % 8 == 0
        x0, x1, x2, x3 = (
            xs[p[0]] ** (m0 // 8),
            xs[p[1]] ** (m1 // 8),
            xs[p[2]] ** (m2 // 8),
            xs[p[3]] ** (m3 // 8),
        )
        zeta4 = zeta8**2
        f1 = x0**4 + x1**4 + zeta4 * (x2**4 + x3**4)
        g1 = x0**4 + x1**4 - zeta4 * (x2**4 + x3**4)
        f2 = x0 * x1 - zeta8 * x2 * x3
        g2 = -2 * prod(x0 * x1 - zeta8**t * x2 * x3 for t in [3, 5, 7])
        super().__init__(variety, [f1, f2], [g1, g2])
