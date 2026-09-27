# from sage.libs.pari import pari
# pari.allocatemem(15_000_000_000)

from src.diagonal_variety import EvenDimensionalDiagonalVariety
from src.formal_algebra import (
    FormalCyclotomicField,
    PolynomialRingOverFormalNumberField,
)
from src.utils.sage_imports import identity_matrix, MPolynomialIdeal
from src.utils.auxiliary import sage_matrix_map
from src.hodge_calculator import HodgeCalculator, BasicHodgeCalculator
from src.hodge_cycles.hodge_cycle_factories import LineFactory
from src.hodge_calculator import HodgeCalculatorFactory
from src.hodge_calculator import BasicHodgeCalculator
from src.utils.sage_imports import QQ, Matrix, binomial, ZZ, vector
from time import perf_counter
import json
from src.utils.sage_imports import RR, zero_matrix, block_matrix
from src.utils.auxiliary import get_pairings, sage_matrix_map
from src.hodge_cycles.hodge_cycle_factories import (
    AokiShiodaType1Factory,
    AokiShiodaType3Factory,
    AokiShiodaType2BFactory,
    ExceptionalTypeCFactory,
    ExceptionalTypeCBFactory,
    ExceptionalTypeNBFactory,
    OrdinaryTypeBBFactory,
    OrdinaryTypeNNFactory,
)
from src.hodge_calculator import ArtinianGoresteinCalculator
from src.formal_algebra import FormalIdealDissector
from src.utils.auxiliary import signed_tuples
from tqdm import tqdm
import signal
import threading
import multiprocessing as mp
from ast import literal_eval
from itertools import product as iterprod
from math import gcd
from src.cycle_searcher import CycleSearcher


class TimeoutException(Exception):
    pass


def set_timeout(seconds):
    timer = threading.Timer(
        seconds, lambda: (_ for _ in ()).throw(TimeoutException())
    )
    timer.start()
    return timer


def handler(signum, frame):
    raise TimeoutException("Timed out!")


# 2. Set the signal handler
signal.signal(signal.SIGALRM, handler)

hodge_calculator_factory = HodgeCalculatorFactory()
X, calculator = hodge_calculator_factory.create((4, 8, 8, 8))
zeta16 = X.formal_base_field.from_str("zeta16")
root4of2 = X.formal_base_field.from_str("root4of2")

factory = AokiShiodaType1Factory(X, [0, 1, 2, 3], root4of2, zeta16)
calculator.compute_periods_from_hodge_cycle_factory(factory, "as1_0123")
# factory = AokiShiodaType1Factory(X, [0, 2, 1, 3], root4of2**2, zeta16)
# factory = AokiShiodaType1Factory(X, [0, 2, 1, 3], root4of2**2, zeta16)

line_data = calculator.get_hodge_cycle_factory_data("lines")
line_coords = line_data["coordinates"]

as1_0123_data = calculator.get_hodge_cycle_factory_data("as1_0123")
as1_0123_coords = as1_0123_data["coordinates"]


print(
    f"Total rank of the space: {calculator.get_rank_of_primitive_hodge_cycles()}"
)
blocked = block_matrix([[line_coords, as1_0123_coords]])
blocked_rank = blocked.rank()
print(f"Total rank of all found cycles: {blocked_rank}")
diag, _, _ = blocked.smith_form()
diag_entries = {diag[i, i] for i in range(min(diag.nrows(), diag.ncols()))}
print(f"Entries in the diagonal of scaled smith normal form: {diag_entries}")

exit()
basis = calculator.get_basis_of_primitive_hodge_cycles()
rank = calculator.get_rank_of_primitive_hodge_cycles()

searcher = CycleSearcher(calculator, 5, tuple([1, 2, 3]), 4)
print(searcher.chunk_size)
exit()
gen_slices = searcher.slice_generator()
for gen_slice_idx, gen_slice in enumerate(gen_slices):
    print(f"SLICE {gen_slice_idx}")
    # for tup in gen_slice:
    #    print(tup)


exit()
factory = LineFactory(X)
calculator.compute_periods_from_hodge_cycle_factory(factory, "lines")
# line_data = calculator.get_hodge_cycle_factory_data("lines")
# line_coords = line_data["coordinates"]
# print(line_coords)
exit()


# print(Matrix(QQ, 30, 20, lambda i, j: line_coords[i, j]))
# exit()
"""
print(
    {
        line_coords[i, j]
        for i in range(line_coords.nrows())
        for j in range(line_coords.ncols())
    }
)
new_line_coords = Matrix(
    QQ,
    line_coords.nrows(),
    line_coords.ncols(),
    lambda i, j: line_coords[i, j] - line_coords[i, 1],
)
print(
    {
        new_line_coords[i, j]
        for i in range(line_coords.nrows())
        for j in range(line_coords.ncols())
    }
)
basis = calculator.get_basis_of_primitive_hodge_cycles()
D, _, _ = basis.smith_form()  # type: ignore
print({D[i, i] for i in range(min(D.nrows(), D.ncols()))})

exit()

"""


hodge_calculator_factory = HodgeCalculatorFactory()
X, calculator = hodge_calculator_factory.create((2, 4, 8, 8))
ag_calculator = ArtinianGoresteinCalculator(calculator)
R_formal, K_formal = X.formal_polynomial_ring, X.formal_base_field
x0, x1, x2, x3 = X.polynomial_variables
ws = (4, 2, 1, 1)
# zeta15 = K_formal.from_str("zeta15")
# root5of3 = K_formal.from_str("root5of3")
# root6of5 = K_formal.from_str("root6of5")
# beta = K_formal.from_str("beta")

root4of2 = K_formal.from_str("root4of2")
zeta16 = K_formal.from_str("zeta16")

eq = (
    zeta16 * x2**3
    + (-(zeta16**2) + root4of2**2) * x2**2 * x3
    + zeta16**3 * x1 * x2
    + x1 * x3
)
print(eq)
print()
print(eq / (-(zeta16**2) + root4of2**2))
print(eq / zeta16)

exit()

start_time = perf_counter()
cycle = (0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0)
ag_ideal = ag_calculator.get_artinian_gorestein_ideal_of(cycle)
print("Computed!")
dissector = FormalIdealDissector(R_formal, ws, ag_ideal)
end_time = perf_counter()
print(end_time - start_time)
print(dissector.get_basis_of_new_elements_of_component(4))

for i in range(1, 9, 1):
    print(dissector.get_dimension_of_new_elements_of_component(i))
exit()


"""

dissector = FormalIdealDissector(R_formal, ws, ag_ideal)
for i in range(1, 10, 1):
    print(dissector.get_dimension_of_new_elements_of_component(i))
    print(dissector.get_basis_of_new_elements_of_component(i))

"""

"""

c1 = -36 * root6of5 * beta**2 + 864 * root6of5**2
c2 = (
    10 * zeta15 * beta**4
    + 864 * zeta15**2 * root6of5**2
    - 540 * zeta15 * root6of5 * beta**2
    + 5 * beta**4
    + 5616 * zeta15 * root6of5**2
    - 252 * root6of5 * beta**2
    + 3888 * root6of5**2
)
c3 = (
    10 * zeta15 * beta**4
    + 864 * zeta15**2 * root6of5**2
    - 540 * zeta15 * root6of5 * beta**2
    + 5 * beta**4
    + 5616 * zeta15 * root6of5**2
    - 216 * root6of5 * beta**2
    + 3024 * root6of5**2
)

P = c1 * x2**6 + c2 * x1 * x2**3 + c3 * x1**2

print(P / c1)
exit()
"""

"""
with open("data_level_3_over_integers.json", "r") as f:
    data = json.load(f)

with open("data_level_4_over_integers.json", "r") as f:
    data2 = json.load(f)

for v in {v[1] for v in data.values()}:
    print(v)

for v in {v[1] for v in data2.values()}:
    print(v)
"""

# factory = LineFactory(X)
# calculator.compute_periods_from_hodge_cycle_factory(factory, "lines")
# line_data = calculator.get_hodge_cycle_factory_data("lines")
# line_coords = line_data["coordinates"]
# print(line_coords.smith_form())

# exit()
# R_formal, K_formal = X.formal_polynomial_ring, X.formal_base_field
# zeta12, root3of2 = K_formal.from_str("zeta12"), K_formal.from_str("root3of2")
# factory = OrdinaryTypeBBFactory(X, [0, 1, 2, 3], zeta12, root3of2)
# calculator.compute_periods_from_hodge_cycle_factory(factory, "bb")


# exit()

if __name__ == "__main__":

    start_time = perf_counter()

    # degree 8: 1655 seconds (standard methods)
    # degree 8: rational methods (11 seconds)

    # print("Creating mat")
    # blocked_matrix = zero_matrix(RR, 600, 900 * 96)
    # print("Created mat")

    d = 8
    ws = (4, 2, 1, 1)
    hodge_calculator_factory = HodgeCalculatorFactory()
    X, calculator = hodge_calculator_factory.create((2, 4, 8, 8))
    R_formal, K_formal = X.formal_polynomial_ring, X.formal_base_field
    basis = calculator.get_basis_of_primitive_hodge_cycles()
    P = calculator.get_period_matrix_of_primitive_hodge_cycles()
    J_hodge = calculator.get_form_idxs_at_infty_in_middle_hodge_comp()
    M = calculator.get_intersection_matrix_of_primitive_hodge_cycles()
    ag_calculator = ArtinianGoresteinCalculator(calculator)

    line_data = calculator.get_hodge_cycle_factory_data("lines")
    old_cycles = line_data["coordinates"]
    # print(old_cycles)
    # exit()

    # form = [0, 0, 7, 13]
    # form_global_idx = calculator.multi_indexes.index(tuple(form))
    # form_local_idx = J_hodge.index(form_global_idx)

    # Jac = R.ideal([xi ** (mi - 1) for xi, mi in zip(xs, exps)])
    # keys = list(polys.keys())
    # tuple_size, level = len(keys), 3
    export_data = {}

    def work(v, q):
        # vpoly = sum(vi * polys[ki] for vi, ki in zip(v, keys))
        # ideal = R_formal.ideal_quotient(Jac, R.ideal(vpoly))
        ideal = ag_calculator.get_artinian_gorestein_ideal_of(v)
        q.put(ideal)

    def run_task(x, timeout=1.0):
        q = mp.Queue()
        p = mp.Process(target=work, args=(x, q))
        p.start()

        p.join(timeout)

        if p.is_alive():
            p.terminate()
            p.join()
            return None
        else:
            return q.get()

    """
    with open("data_level_4_over_integers.json", "r") as f:
        data = json.load(f)
    for cycle_str in data:
        cycle = literal_eval(cycle_str)
        cycle_vec = Matrix(ZZ, 32, 1, cycle)
        periods_at_form = lambda A: vector((A.T * P)[:, form_local_idx])
        period = periods_at_form(cycle_vec)[0]
        if period == 0:
            print(f"Period zero at form.")
            continue
        print("=" * 20)
        print(cycle)
        ideal: MPolynomialIdeal = run_task(cycle)  # type: ignore
        dissector = FormalIdealDissector(R_formal, ws, ideal)
        for i in range(1, 11, 1):
            print(
                i,
                ":",
                dissector.get_dimension_of_new_elements_of_component(i),
            )
    exit()
    """

    # MAKE MULT!!!
    # mult = 2
    tuple_size, level = 15, 2
    mult_values = [1, 2, 3, 4]
    mults = iterprod(*([mult_values] * level))
    trivial_mult_value = tuple([1] * level)
    for cycle, mult in tqdm(
        iterprod(signed_tuples(tuple_size, level), mults),
        desc=f"Seaching in level {level}",
        total=binomial(tuple_size, level)
        * 2 ** (level - 1)
        * len(mult_values) ** level,
    ):
        if gcd(*mult) != 1:  # or mult == trivial_mult_value:
            continue
        mult_cycle = list(cycle)
        curr_mult_idx = 0
        for i in range(len(mult_cycle)):
            if mult_cycle[i] != 0:
                mult_cycle[i] *= mult[curr_mult_idx]
                curr_mult_idx += 1
        cycle_vec = Matrix(ZZ, tuple_size, 1, tuple(mult_cycle))
        norm = -cycle_vec.T * M * cycle_vec
        if norm[0, 0] > 25:
            # print(f"{str(cycle):<20} norm = {norm}, too big!")
            continue
        # print(f"{cycle}\nNorm: {norm}")
        # periods_at_form = lambda A: vector((A.T * P)[:, form_local_idx])
        # period = periods_at_form(cycle_vec)[0]
        # if period == 0:
        #    print(f"Period zero at form.")
        #    continue
        # try:
        #    sol = old_cycles.solve_right(cycle_vec)
        #    print(f"{str(cycle):<100} is old")
        #    continue
        # except:
        #    pass
        intersections = list(vector(old_cycles.T * M * cycle_vec))
        print(f"Norm: {norm}")
        print(f"Intersection entries with lines: {set(intersections)}")
        print(cycle)
        # number_of_good_intersections = len(
        #    [
        #        x
        #        for x in intersections
        #        if x in [1, -1, 0, QQ(1) / 2, -QQ(1) / 2]
        #    ]
        # )
        # if number_of_good_intersections < 30:
        #    print(f"Too few good intersections.")
        #    continue
        calculated = False

        ideal = run_task(cycle)
        if ideal is None:
            print(f"Timeout.")
            continue
        dissector = FormalIdealDissector(R_formal, tuple(ws), ideal)
        good_candidate, i = False, 0
        basis: list | None = None
        while True:
            i += 1
            if i > d // 2:
                print(f"Reached i > {d//2}.")
                break
            basis = dissector.get_basis_of_new_elements_of_component(i)
            if basis == []:
                continue
            if any(len(el.monomials()) == 1 for el in basis):
                print(f"bad generators (on {i}-th grading).")
                break
            dim = dissector.get_dimension_of_new_elements_of_component(i)
            if dim > 2 and 2 * i != d:
                print("dimension of first component too high!")
                break
            good_candidate = True
            break
        if good_candidate:
            print(i, basis)
            export_data[str(cycle)] = (i, str(basis))
        else:
            print("bad candidate")
    with open(
        f"small_degree_{d}_data_level_{level}_over_integers_reversed.json",
        "w",
    ) as f:
        json.dump(export_data, f)
    exit()

exit()
line_data = calculator.get_hodge_cycle_factory_data("lines")
line_data = line_data["coordinates"]

line_data = [line_data[i, 2] for i in range(line_data.nrows())]

gorestein = ArtinianGoresteinCalculator(calculator)
ideal = gorestein.get_artinian_gorestein_ideal_of(line_data)
print(ideal)

dissector = FormalIdealDissector(X.formal_polynomial_ring, X.weights, ideal)
for i in range(6):
    print(dissector.get_dimension_of_new_elements_of_component(i))

exit()

# root3of2 = K_formal.from_str("root3of2")
# zeta12 = K_formal.from_str("zeta12")
# root3 = K_formal.from_str("root3")
root6of2 = K_formal.from_str("root6of2")
root4of3 = K_formal.from_str("root4of3")
zeta24 = K_formal.from_str("zeta24")
alpha = K_formal.from_str("alpha")
zeta12 = zeta24**2
root3of2 = root6of2**2
root2 = root6of2**3
# factory = AokiShiodaType2BFactory(X, [0, 1, 2, 3], root4of2, zeta16)
factory = ExceptionalTypeNBFactory(X, [0, 1, 2, 3], zeta12, root2)
calculator.compute_periods_from_hodge_cycle_factory(factory, "nb")

end_time = perf_counter()
print(end_time - start_time)

exit()


# line_data = calculator.get_hodge_cycle_factory_data("lines")
# line_coords = line_data["coordinates"]
# ncols, nrows = line_coords.ncols(), line_coords.nrows()
# print({line_coords[i, j] for i in range(nrows) for j in range(ncols)})


exit()

period_matrix = calculator.get_period_matrix_of_primitive_hodge_cycles()
line_data = calculator.get_hodge_cycle_factory_data("lines_wrong")
line_periods = line_data["period_matrix"]

hodge_period_matrix_blocked = (
    K_formal.convert_to_rational_horizontally_blocked_matrix(period_matrix)
)
period_matrix_to_solve_blocked = (
    K_formal.convert_to_rational_horizontally_blocked_matrix(line_periods)
)
period_coords = hodge_period_matrix_blocked.solve_left(
    period_matrix_to_solve_blocked
).T
line_coords = Matrix(QQ, period_coords)  # Solution must lie inside (1/d)*ZZ
line_rank = int(line_coords.rank())

data = {
    "rank": int(line_rank),
    "number_of_cycles": line_data["number_of_cycles"],
    "cycle_ids": line_data["cycle_ids"],
    "period_matrix": sage_matrix_map(str, line_periods),
    "coordinates": sage_matrix_map(str, line_coords),
}

calculator.write_data_on_json("lines", data)

exit()

line_data2 = calculator.get_hodge_cycle_factory_data("lines2")


print(line_periods)

print()

print(line_data2["period_matrix"])
assert line_data == line_data2


"""
line_factory = LineFactory(X)
calculator.compute_periods_from_hodge_cycle_factory(line_factory, "lines2")

hodge_basis = calculator.get_basis_of_primitive_hodge_cycles()
hodge_periods = calculator.get_period_matrix_of_primitive_hodge_cycles()
line_data = calculator.get_hodge_cycle_factory_data("lines2")
line_data_correct = calculator.get_hodge_cycle_factory_data("lines")
assert line_data == line_data_correct

line_coords = line_data["coordinates"]
line_periods = line_data["period_matrix"]

hodge_periods_blocked = K_formal.convert_to_rational_horizontally_blocked_matrix(hodge_periods)
line_periods_blocked = K_formal.convert_to_rational_horizontally_blocked_matrix(line_periods)
print("asserting...")
assert line_coords.T * hodge_periods == line_periods
assert line_coords.T * hodge_periods_blocked == line_periods_blocked
"""

exit()

"""
zeta24base**8 - zeta24base**4 + 1,
root6of2base**3 - root2base,
root4of3base**2 - root3base,
alphabase**2 - root2base * root4of3base * (root3base - 1),
"""

exit()

# period_matrix = calculator.get_period_matrix_of_primitive_hodge_cycles()
# for i in range(period_matrix.nrows()):
#    for j in range(period_matrix.ncols()):
#        input()
#        print(period_matrix[i, j])
# line_data = calculator.get_hodge_cycle_factory_data("lines")
# line_coords = line_data["coordinates"]
# ncols, nrows = line_coords.ncols(), line_coords.nrows()
# print({line_coords[i, j] for i in range(nrows) for j in range(ncols)})
# exit()

line_factory = LineFactory(X)
calculator.compute_periods_from_hodge_cycle_factory(line_factory, "lines2")

hodge_basis = calculator.get_basis_of_primitive_hodge_cycles()
hodge_periods = calculator.get_period_matrix_of_primitive_hodge_cycles()
line_data = calculator.get_hodge_cycle_factory_data("lines2")
line_coords = line_data["coordinates"]
line_periods = line_data["period_matrix"]

hodge_periods_blocked = (
    K_formal.convert_to_rational_horizontally_blocked_matrix(hodge_periods)
)
line_periods_blocked = (
    K_formal.convert_to_rational_horizontally_blocked_matrix(line_periods)
)
print("asserting...")
assert line_coords.T * hodge_periods == line_periods
assert line_coords.T * hodge_periods_blocked == line_periods_blocked

exit()

line_data = calculator.get_hodge_cycle_factory_data("lines")
line_coords = line_data["coordinates"]

ncols, nrows = line_coords.ncols(), line_coords.nrows()
print(nrows, ncols)
print(line_data["rank"])


exit()
print({line_coords[i, j] for i in range(nrows) for j in range(ncols)})


exit()
line_factory = LineFactory(X)
calculator.compute_periods_from_hodge_cycle_factory(line_factory, "lines")

end_time = perf_counter()
print(end_time - start_time)

exit()
hodge_basis = calculator.get_basis_of_primitive_hodge_cycles()
hodge_periods = calculator.get_period_matrix_of_primitive_hodge_cycles()
line_data = calculator.get_hodge_cycle_factory_data("lines")
line_coords = line_data["coordinates"]
line_periods = line_data["period_matrix"]

assert line_coords.T * hodge_periods == line_periods

ncols, nrows = line_coords.ncols(), line_coords.nrows()
print(hodge_basis.nrows(), hodge_basis.ncols())
print(nrows, ncols)
print({line_coords[i, j] for i in range(nrows) for j in range(ncols)})

new_coords = Matrix(
    QQ, nrows, ncols, lambda i, j: line_coords[i, j] - line_coords[i, 0]
)
print({new_coords[i, j] for i in range(nrows) for j in range(ncols)})


# periods = calculator.get_period_matrix_of_primitive_hodge_cycles()
# intersection = calculator.get_intersection_matrix_of_primitive_hodge_cycles()
# print("Intersection calculated!")
exit()

print("Importing period matrix.")
P = calculator.get_period_matrix_of_primitive_hodge_cycles()
print("Size of period matrix", P.nrows(), P.ncols())

Prat = K_formal.convert_to_rational_horizontally_blocked_matrix(P)
print("Size of blocked period matrix", Prat.nrows(), Prat.ncols())
V = Matrix(QQ, 1, Prat.ncols(), lambda i, j: 1)
X = Prat.solve_left(V).T
print("Solved!")


"""
print("Size of blocked period matrix", Prat.nrows(), Prat.ncols())
print("Computing right-inverse.")
Q = Prat.pseudoinverse()
print("Right-inverse computed. Size: ", Q.nrows(), Q.ncols())
print(Prat * Q == identity_matrix(RR, P.nrows()))
I = identity_matrix(RR, P.nrows())
print((Prat * Q - I).norm() < 0.00000001)

end_time = perf_counter()
print(end_time - start_time)

exit()

print("Computing right-inverse.")
Q = P.pseudoinverse()
print("Right-inverse computed. Size: ", Q.nrows(), Q.ncols())
print("Exporting...")
data = {"right_inverse": sage_matrix_map(str, Q)}
with open(f"./right_inverse_deg_{d}.json", "w") as f:
    json.dump(data, f)
print("Exported successfully!")


exit()

for d in [5]:

    start_time = perf_counter()
    # ======================= #

    print(f"Computing for degree {d}")

    hodge_calculator_factory = HodgeCalculatorFactory()
    X, calculator = hodge_calculator_factory.create((d, d, d, d))
    factory = LineFactory(X)
    # lines = factory.get_hodge_cycles()
    # print(len(lines))
    # for line_id, line in lines.items():
    #    print(line_id)
    calculator.compute_periods_from_hodge_cycle_factory(factory, "lines2")
    # line_data = calculator.get_hodge_cycle_factory_data("lines")
    # print(line_data["coordinates"])

    print(f"Finished degree {d}")

    # ======================= #
    end_time = perf_counter()
    print(end_time - start_time)
"""
