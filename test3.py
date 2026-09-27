from src.hodge_calculator.hodge_calculator_factory import (
    HodgeCalculatorFactory,
)
from src.hodge_cycles.hodge_cycle_factories import (
    AokiShiodaType3Factory,
    AokiShiodaType1Factory,
    LineFactory,
)

"""
d = 9
hodge_calculator_factory = HodgeCalculatorFactory()
X, calculator = hodge_calculator_factory.create((d, d, d, d))
K_formal = X.formal_base_field

line_factory = LineFactory(X)
calculator.compute_periods_from_hodge_cycle_factory(line_factory, "lines")

root3of3 = K_formal.from_str("root3of3")
zeta18 = K_formal.from_str("zeta18")
as3_factory = AokiShiodaType3Factory(X, [0, 1, 2, 3], root3of3, zeta18)
calculator.compute_periods_from_hodge_cycle_factory(as3_factory, "as3")
"""

d = 10
hodge_calculator_factory = HodgeCalculatorFactory()
X, calculator = hodge_calculator_factory.create((d, d, d, d))
K_formal = X.formal_base_field

line_factory = LineFactory(X)
calculator.compute_periods_from_hodge_cycle_factory(line_factory, "lines")

root5of2 = K_formal.from_str("root5of2")
zeta20 = K_formal.from_str("zeta20")
as1_factory = AokiShiodaType1Factory(X, [0, 1, 2, 3], root5of2, zeta20)
calculator.compute_periods_from_hodge_cycle_factory(as1_factory, "as1")
