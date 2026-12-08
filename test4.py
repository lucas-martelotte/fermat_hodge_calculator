from src.hodge_calculator.hodge_calculator_factory import (
    HodgeCalculatorFactory,
)
from src.hodge_cycles.hodge_cycle_factories import (
    OrdinaryTypeHHFactory,
    OrdinaryTypeTwistedHHFactory,
    OrdinaryTypeTwistedLLFactory,
    OrdinaryTypeTwistedLNFactory,
    OrdinaryTypeLFactory,
    OrdinaryTypeLNFactory,
)
from src.formal_algebra.formal_ideal_dissector import FormalIdealDissector
from src.hodge_calculator.artinian_gorestein_calculator import (
    ArtinianGoresteinCalculator,
)
import json
from cysignals.alarm import alarm, cancel_alarm
from cysignals.signals import AlarmInterrupt

hodge_calculator_factory = HodgeCalculatorFactory()
X, calculator = hodge_calculator_factory.create((8, 8, 8, 8))
K_formal = X.formal_base_field

zeta16 = K_formal.from_str("zeta16")
root4of2 = K_formal.from_str("root4of2")
zeta8 = zeta16**2

# hh_factory = OrdinaryTypeHHFactory(X, zeta8, root4of2, 1, 7)
# hh_data = calculator.get_hodge_cycle_factory_data("twisted_hh_1_1")
# hh_coords = hh_data["coordinates"]

with open("reps.json", "r") as f:
    data = json.load(f)
reps = data["reps"]

ag_calculator = ArtinianGoresteinCalculator(calculator)
print("Starting computation...")
for i in range(1284, len(reps), 1):
    rep = reps[i]
    cycle = tuple(rep)
    print(f"Current cycle (index = {i}): {cycle}")
    with open("last_index.txt", "w") as f:
        f.write(f"{i}")
    try:
        alarm(10)
        ag_ideal = ag_calculator.get_artinian_gorestein_ideal_of(cycle)
        cancel_alarm()
        print("Computed ideal")
        with open("good_indexes.txt", "a") as f:
            f.write(f"{i}\n")
        print()
        """
        ideal_dissector = FormalIdealDissector(
            X.formal_polynomial_ring, X.weights, ag_ideal
        )
        for k in range(2, 5):
            print(
                f"{k}:\t",
                ideal_dissector.get_basis_of_new_elements_of_component(k),
            )
        """
    except AlarmInterrupt:
        print("Timeout!")
    print()
    # print("Waiting input for next...")
    # input()
