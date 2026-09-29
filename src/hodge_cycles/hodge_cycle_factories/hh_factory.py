from src.diagonal_variety import EvenDimensionalDiagonalVariety
from ..hodge_cycle_factory import AlgebraicPrimePrimitiveHodgeCycle
from ..complete_intersection_factory import CompleteIntersection
from ..hodge_cycle_factory import HodgeCycleFactory
from src.utils.sage_imports import prod, PolynomialQuotientRingElement
from ..complete_intersection_factory import CompleteIntersectionFactory
from itertools import product as iterprod
from src.utils.auxiliary import get_pairings
from math import gcd


class OrdinaryTypeHHFactory(CompleteIntersectionFactory):
    def __init__(
        self,
        variety: EvenDimensionalDiagonalVariety,
        zeta8: PolynomialQuotientRingElement,
        root4of2: PolynomialQuotientRingElement,
        a: int,
        b: int,
    ):
        """
        To simplify the implementation, this class only accepts the
        Fermat surface of degree 8.

        The numbers a and b are odd integers mod 4 such that a - b = 2 (mod 4).
        This represents the cycle given by equations

        x0^2 + x1^2 - zeta8^a * root4of2 * x2 * x3 = 0
        x2^2 + x3^2 - zeta8^b * root4of2 * x0 * x1 = 0
        """
        assert variety.dimension == 2  # Only defined for surfaces
        assert (b - a) % 4 == 2
        assert b in [1, 3, 5, 7]  # I think the only possibilities for (a,b)
        assert a in [1, 3, 5, 7]  # are (1, 3), (1, 7), (5, 3), (5, 7)
        self.base_permutation = [0, 1, 2, 3]
        xs, ms = variety.polynomial_variables, variety.exps
        m0, m1, m2, m3 = ms[0], ms[1], ms[2], ms[3]
        assert m0 == 8 and m1 == 8 and m2 == 8 and m3 == 8
        x0, x1, x2, x3 = (xs[0], xs[1], xs[2], xs[3])
        f1 = x0**2 + x1**2 - zeta8**a * root4of2 * x2 * x3
        g1 = prod(
            x0**2 + x1**2 - zeta8**t * root4of2 * x2 * x3
            for t in [1, 3, 5, 7]
            if (t - a) % 8 != 0
        )
        g1 = g1 - 4 * x0**2 * x1**2 * (
            x0**2 + x1**2 + zeta8**a * root4of2 * x2 * x3
        )

        f2 = x2**2 + x3**2 - zeta8**b * root4of2 * x0 * x1
        g2 = prod(
            x2**2 + x3**2 - zeta8**t * root4of2 * x0 * x1
            for t in [1, 3, 5, 7]
            if (t - b) % 8 != 0
        )
        g2 = g2 - 4 * x2**2 * x3**2 * (
            (x2**2 + x3**2) + zeta8**b * root4of2 * x0 * x1
        )
        super().__init__(variety, [f1, f2], [g1, g2])
