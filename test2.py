from src.hodge_calculator.hodge_calculator_factory import (
    HodgeCalculatorFactory,
)
from src.utils.sage_imports import Matrix, ZZ
from time import perf_counter
import json

d = 10
print(f"Computing for degree: {d}")

hodge_calculator_factory = HodgeCalculatorFactory()
X, calculator = hodge_calculator_factory.create((d, d, d, d))
K_formal = X.formal_base_field

hodge_cycle_basis = calculator.get_basis_of_primitive_hodge_cycles()
print(f"Size: {hodge_cycle_basis.nrows()} x {hodge_cycle_basis.ncols()} \n")

print("Computing column space.")
start_time = perf_counter()
cs = hodge_cycle_basis.column_space()
end_time = perf_counter()
print(f"Total time: {end_time - start_time}\n")


print("Computing saturation.")
start_time = perf_counter()
sat = cs.saturation()
end_time = perf_counter()
print(f"Total time: {end_time - start_time}\n")


was_saturated = sat == cs
print(f"Was already saturated: {was_saturated}\n")


print("Computing basis of saturation.")
start_time = perf_counter()
sat_basis = sat.basis_matrix().T
end_time = perf_counter()
print(f"Total time: {end_time - start_time}\n")

with open(
    f"./data/{d}_2/{d}_{d}_{d}_{d}/basis_of_primitive_hodge_cycles.json", "r"
) as f:
    data = json.load(f)
data["basis_of_primitive_hodge_cycles"] = [
    [int(r) for r in row] for row in sat_basis
]
with open(
    f"./data/{d}_2/{d}_{d}_{d}_{d}/new_basis_of_primitive_hodge_cycles.json",
    "w",
) as f:
    json.dump(data, f)
