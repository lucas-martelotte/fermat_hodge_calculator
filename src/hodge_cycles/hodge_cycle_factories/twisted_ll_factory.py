from src.diagonal_variety import EvenDimensionalDiagonalVariety
from ..hodge_cycle_factory import AlgebraicPrimePrimitiveHodgeCycle
from ..complete_intersection_factory import CompleteIntersection
from ..hodge_cycle_factory import HodgeCycleFactory
from src.utils.sage_imports import prod, PolynomialQuotientRingElement
from ..complete_intersection_factory import CompleteIntersectionFactory
from itertools import product as iterprod
from src.utils.auxiliary import get_pairings
from math import gcd


class OrdinaryTypeTwistedLLFactory(CompleteIntersectionFactory):
    def __init__(
        self,
        variety: EvenDimensionalDiagonalVariety,
        zeta16: PolynomialQuotientRingElement,
    ):
        """
        To simplify the implementation, this class only accepts the
        Fermat surface of degree 8.

        The numbers a and b are odd integers mod 4 such that a + b = 2 (mod 4).
        This represents the cycle given by equations

        (x0^2 + x1^2)^2 + sqrt(2) * x0^2 * x1^2 - sqrt(2) * sqrt(2 + sqrt(2)) * x2 * x3 * (x2**2 + x3**2) = 0
        (x2^2 + x3^2)^2 + sqrt(2) * x2^2 * x3^2 - sqrt(2) * sqrt(2 + sqrt(2)) * x0 * x1 * (x0**2 + x1**2) = 0
        """
        assert variety.dimension == 2  # Only defined for surfaces
        self.base_permutation = [0, 1, 2, 3]
        xs, ms = variety.polynomial_variables, variety.exps
        m0, m1, m2, m3 = ms[0], ms[1], ms[2], ms[3]
        assert m0 == 8 and m1 == 8 and m2 == 8 and m3 == 8
        x0, x1, x2, x3 = (xs[0], xs[1], xs[2], xs[3])
        # u = sqrt(2) * sqrt(2 + sqrt(2))
        u = -(zeta16**7) - zeta16**5 + zeta16**3 + zeta16
        root2 = zeta16**2 - zeta16**6
        f1 = (
            (x0**2 + x1**2) ** 2
            + root2 * x0**2 * x1**2
            - u * x2 * x3 * (x2**2 + x3**2)
        )
        g1 = (
            (x0**2 + x1**2) ** 2
            + root2 * x0**2 * x1**2
            + u * x2 * x3 * (x2**2 + x3**2)
        )
        f2 = (
            (x2**2 + x3**2) ** 2
            + root2 * x2**2 * x3**2
            - u * x0 * x1 * (x0**2 + x1**2)
        )
        g2 = (
            (x2**2 + x3**2) ** 2
            + root2 * x2**2 * x3**2
            + u * x0 * x1 * (x0**2 + x1**2)
        )
        super().__init__(variety, [f1, f2], [g1, g2])
