from src.hodge_calculator.hodge_calculator_factory import (
    HodgeCalculatorFactory,
)
from src.formal_algebra.formal_ideal_dissector import FormalIdealDissector
from src.hodge_calculator.artinian_gorestein_calculator import (
    ArtinianGoresteinCalculator,
)
import json
from cysignals.alarm import alarm, cancel_alarm
from cysignals.signals import AlarmInterrupt
from itertools import product as iterprod
from src.utils.sage_imports import PolynomialRing, prod
from src.hodge_cycles.complete_intersection_solver import (
    CompleteIntersectionSolver,
)

hodge_calculator_factory = HodgeCalculatorFactory()

d = 9

if d == 8:
    X, calculator = hodge_calculator_factory.create((8, 8, 8, 8))
    K_formal = X.formal_base_field
    x0, x1, x2, x3 = X.polynomial_variables
    xs = [x0, x1, x2, x3]
    K = K_formal.K

    zeta16 = K_formal.from_str("zeta16")
    root4of2 = K_formal.from_str("root4of2")
    root2 = root4of2**2
    zeta8 = zeta16**2

    solver = CompleteIntersectionSolver(X)

    f1 = (
        (x0**2 + x1**2) ** 2
        + root2 * x2**2 * x3**3
        - root2 * root4of2 * x0 * x1 * (x2**2 + x3**2)
    )
    f2 = (
        (x2**2 + x3**2) ** 2
        + root2 * x0**2 * x1**3
        - root2 * root4of2 * x2 * x3 * (x0**2 + x1**2)
    )

    print(solver.solve(f1, f2))
elif d == 9:
    X, calculator = hodge_calculator_factory.create((9, 9, 9, 9))
    K_formal = X.formal_base_field
    x0, x1, x2, x3 = X.polynomial_variables
    xs = [x0, x1, x2, x3]
    K = K_formal.K

    zeta9 = K_formal.from_str("zeta9")
    root3of3 = K_formal.from_str("root3of3")
    zeta3 = zeta9**2

    solver = CompleteIntersectionSolver(X)

    f1 = x0**3 + x1**3 - zeta3 * root3of3 * x2 * x3 * (x2 + x3)
    f2 = x2**3 + x3**3 - zeta3**2 * root3of3 * x0 * x1 * (x0 + x1)

    print(solver.solve(f1, f2))
