from src.hodge_calculator.hodge_calculator_factory import (
    HodgeCalculatorFactory,
)
from src.hodge_cycles.hodge_cycle_factories import (
    OrdinaryTypeHHFactory,
    OrdinaryTypeTwistedHHFactory,
)
from src.formal_algebra.formal_ideal_dissector import FormalIdealDissector
from src.hodge_calculator.artinian_gorestein_calculator import (
    ArtinianGoresteinCalculator,
)

hodge_calculator_factory = HodgeCalculatorFactory()
X, calculator = hodge_calculator_factory.create((8, 8, 8, 8))
K_formal = X.formal_base_field

zeta8 = K_formal.from_str("zeta8")
root4of2 = K_formal.from_str("root4of2")

# factory = OrdinaryTypeTwistedHHFactory(X, zeta8, 1, 1)
# calculator.compute_periods_from_hodge_cycle_factory(factory, "twisted_hh_1_1")


hh_factory = OrdinaryTypeHHFactory(X, zeta8, root4of2, 1, 7)
ag_calculator = ArtinianGoresteinCalculator(calculator)
hh_data = calculator.get_hodge_cycle_factory_data("twisted_hh_1_1")
hh_coords = hh_data["coordinates"]
for j in range(10):
    cycle = tuple(hh_coords[i, j] for i in range(175))
    ag_ideal = ag_calculator.get_artinian_gorestein_ideal_of(cycle)
    print("Computed ideal")
    print()
    ideal_dissector = FormalIdealDissector(
        X.formal_polynomial_ring, X.weights, ag_ideal
    )
    for k in range(2, 5):
        print(
            f"{k}:\t",
            ideal_dissector.get_basis_of_new_elements_of_component(k),
        )
    print()
    input()
