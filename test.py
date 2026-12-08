from sage.libs.pari import pari

pari.allocatemem(4_000_000_000)

from src.diagonal_variety import EvenDimensionalDiagonalVariety
from src.formal_algebra import (
    FormalCyclotomicField,
    PolynomialRingOverFormalNumberField,
)
from src.utils.sage_imports import identity_matrix
from src.utils.auxiliary import sage_matrix_map
from src.hodge_calculator import HodgeCalculator, BasicHodgeCalculator
from src.hodge_cycles.hodge_cycle_factories import LineFactory
from src.hodge_calculator import HodgeCalculatorFactory
from src.hodge_calculator import BasicHodgeCalculator
from src.utils.sage_imports import QQ, Matrix, ZZ, block_matrix, vector
from time import perf_counter
import json
from src.utils.sage_imports import RR, zero_matrix
from src.utils.auxiliary import get_pairings, sage_matrix_map
from src.hodge_cycles.hodge_cycle_factories import (
    OrdinaryTwistedAokiShiodaType2BFactory,
    AokiShiodaType1Factory,
    AokiShiodaType3Factory,
    AokiShiodaType2BFactory,
    OrdinaryTypeNNN2Factory,
    OrdinaryTypeNNN1Factory,
)
from src.hodge_calculator.artinian_gorestein_calculator import (
    ArtinianGoresteinCalculator,
)
from src.formal_algebra.formal_ideal_dissector import FormalIdealDissector
from itertools import product as iterprod
from src.utils.auxiliary import signed_tuples
from src.utils.sage_imports import prod, FreeModule, ZZ
import json

start_time = perf_counter()

hodge_calculator_factory = HodgeCalculatorFactory()

degrees_to_check = [6]  # [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]

# degree 2 surface
if 2 in degrees_to_check:
    print("Analyzing degree 2 surface...")
    X, calculator = hodge_calculator_factory.create((2, 2, 2, 2))
    K_formal = X.formal_base_field
    total_rank = calculator.get_rank_of_primitive_hodge_cycles()
    print(f"Total degree of primitive hodge cycles: {total_rank}")

    line_data = calculator.get_hodge_cycle_factory_data("lines")
    line_rank = line_data["rank"]
    line_coords = Matrix(ZZ, line_data["coordinates"])
    print(f"Total rank of lines: {line_rank}")

    diag, _, _ = line_coords.smith_form()
    diag_entries = {diag[i, i] for i in range(min(diag.nrows(), diag.ncols()))}
    print(f"Entries in the diagonal of scaled smith normal form: {diag_entries}")
    print("=======================")

if 3 in degrees_to_check:
    print("Analyzing degree 3 surface...")
    X, calculator = hodge_calculator_factory.create((3, 3, 3, 3))
    K_formal = X.formal_base_field
    total_rank = calculator.get_rank_of_primitive_hodge_cycles()
    print(f"Total degree of primitive hodge cycles: {total_rank}")

    line_data = calculator.get_hodge_cycle_factory_data("lines")
    line_rank = line_data["rank"]
    line_coords = Matrix(ZZ, line_data["coordinates"])
    print(f"Total rank of lines: {line_rank}")

    diag, _, _ = line_coords.smith_form()
    diag_entries = {diag[i, i] for i in range(min(diag.nrows(), diag.ncols()))}
    print(f"Entries in the diagonal of scaled smith normal form: {diag_entries}")
    print("=======================")

if 4 in degrees_to_check:
    print("Analyzing degree 4 surface...")
    X, calculator = hodge_calculator_factory.create((4, 4, 4, 4))
    K_formal = X.formal_base_field
    total_rank = calculator.get_rank_of_primitive_hodge_cycles()
    print(f"Total degree of primitive hodge cycles: {total_rank}")

    line_data = calculator.get_hodge_cycle_factory_data("lines")
    line_rank = line_data["rank"]
    line_coords = Matrix(ZZ, line_data["coordinates"])
    print(f"Total rank of lines: {line_rank}")

    diag, _, _ = line_coords.smith_form()
    diag_entries = {diag[i, i] for i in range(min(diag.nrows(), diag.ncols()))}
    print(f"Entries in the diagonal of scaled smith normal form: {diag_entries}")
    print("=======================")

if 5 in degrees_to_check:
    print("Analyzing degree 5 surface...")
    X, calculator = hodge_calculator_factory.create((5, 5, 5, 5))
    K_formal = X.formal_base_field
    total_rank = calculator.get_rank_of_primitive_hodge_cycles()
    print(f"Total degree of primitive hodge cycles: {total_rank}")

    line_data = calculator.get_hodge_cycle_factory_data("lines")
    line_rank = line_data["rank"]
    line_coords = Matrix(ZZ, line_data["coordinates"])
    print(f"Total rank of lines: {line_rank}")

    diag, _, _ = line_coords.smith_form()
    diag_entries = {diag[i, i] for i in range(min(diag.nrows(), diag.ncols()))}
    print(f"Entries in the diagonal of scaled smith normal form: {diag_entries}")
    print("=======================")

if 6 in degrees_to_check:
    print("Analyzing degree 6 surface...")
    X, calculator = hodge_calculator_factory.create((6, 6, 6, 6))
    K_formal = X.formal_base_field
    total_rank = calculator.get_rank_of_primitive_hodge_cycles()
    print(f"Total degree of primitive hodge cycles: {total_rank}")

    line_data = calculator.get_hodge_cycle_factory_data("lines")
    line_rank = line_data["rank"]
    line_coords = Matrix(ZZ, line_data["coordinates"])
    print(f"Total rank of lines: {line_rank}")

    as1_data = calculator.get_hodge_cycle_factory_data("as1")
    as1_rank = as1_data["rank"]
    as1_coords = Matrix(ZZ, as1_data["coordinates"])
    print(f"Total rank of aoki-shioda of type 1: {as1_rank}")

    as3_data = calculator.get_hodge_cycle_factory_data("as3")
    as3_rank = as3_data["rank"]
    as3_coords = Matrix(ZZ, as3_data["coordinates"])
    print(f"Total rank of aoki-shioda of type 3: {as3_rank}")

    bb_data = calculator.get_hodge_cycle_factory_data("bb")
    bb_rank = bb_data["rank"]
    bb_coords = Matrix(ZZ, bb_data["coordinates"])
    print(f"Total rank of cycles of type bb: {bb_rank}")

    blocked = block_matrix([[line_coords, as1_coords]])
    blocked_rank = blocked.rank()
    print(f"Total rank of all found cycles: {blocked_rank}")
    diag, _, _ = blocked.smith_form()
    diag_entries = {diag[i, i] for i in range(min(diag.nrows(), diag.ncols()))}
    print(f"Entries in the diagonal of scaled smith normal form: {diag_entries}")
    print("=======================")

if 7 in degrees_to_check:
    print("Analyzing degree 7 surface...")
    X, calculator = hodge_calculator_factory.create((7, 7, 7, 7))
    K_formal = X.formal_base_field
    total_rank = calculator.get_rank_of_primitive_hodge_cycles()

    print(f"Total degree of primitive hodge cycles: {total_rank}")
    line_data = calculator.get_hodge_cycle_factory_data("lines")
    line_rank = line_data["rank"]
    line_coords = Matrix(ZZ, line_data["coordinates"])
    print(f"Total rank of lines: {line_rank}")

    diag, _, _ = line_coords.smith_form()
    diag_entries = {diag[i, i] for i in range(min(diag.nrows(), diag.ncols()))}
    print(f"Entries in the diagonal of scaled smith normal form: {diag_entries}")
    print("=======================")

if 8 in degrees_to_check:
    print("Analyzing degree 8 surface...")
    X, calculator = hodge_calculator_factory.create((8, 8, 8, 8))
    K_formal = X.formal_base_field
    total_rank = calculator.get_rank_of_primitive_hodge_cycles()
    print(f"Total degree of primitive hodge cycles: {total_rank}")

    # root4of2 = K_formal.from_str("root4of2")
    # zeta8 = K_formal.from_str("zeta16") ** 2
    # factory = OrdinaryTypeNNN2Factory(X, [0, 1, 2, 3], zeta8)
    # calculator.compute_periods_from_hodge_cycle_factory(factory, "nnn2")

    line_data = calculator.get_hodge_cycle_factory_data("lines")
    line_rank = line_data["rank"]
    line_coords = Matrix(ZZ, line_data["coordinates"])
    print(f"Total rank of lines: {line_rank}")

    as1_data = calculator.get_hodge_cycle_factory_data("as1")
    as1_rank = as1_data["rank"]
    as1_coords = Matrix(ZZ, as1_data["coordinates"])
    print(f"Total rank of aoki-shioda of type 1: {as1_rank}")

    as2b_data = calculator.get_hodge_cycle_factory_data("as2b")
    as2b_rank = as2b_data["rank"]
    as2b_coords = Matrix(ZZ, as2b_data["coordinates"])
    print(f"Total rank of aoki-shioda of type 2B: {as2b_rank}")

    hh_1_3_data = calculator.get_hodge_cycle_factory_data("hh_1_3")
    hh_1_3_rank = hh_1_3_data["rank"]
    hh_1_3_coords = Matrix(ZZ, hh_1_3_data["coordinates"])
    print(f"Total rank of ordinary cycles of type HH_1_3: {hh_1_3_rank}")

    """
    l_data = calculator.get_hodge_cycle_factory_data("l")
    l_rank = l_data["rank"]
    l_coords = Matrix(ZZ, l_data["coordinates"])
    print(f"Total rank of ordinary cycles of type L: {l_rank}")

    ln_data = calculator.get_hodge_cycle_factory_data("ln")
    ln_rank = ln_data["rank"]
    ln_coords = Matrix(ZZ, ln_data["coordinates"])
    print(f"Total rank of ordinary cycles of type LN: {ln_rank}")

    twisted_ln_data = calculator.get_hodge_cycle_factory_data("twisted_ln")
    twisted_ln_rank = twisted_ln_data["rank"]
    twisted_ln_coords = Matrix(ZZ, twisted_ln_data["coordinates"])
    print(
        f"Total rank of ordinary cycles of type Twisted LN: {twisted_ln_rank}"
    )

    twisted_ll_data = calculator.get_hodge_cycle_factory_data("twisted_ll")
    twisted_ll_rank = twisted_ll_data["rank"]
    twisted_ll_coords = Matrix(ZZ, twisted_ll_data["coordinates"])
    print(
        f"Total rank of ordinary cycles of type Twisted LL: {twisted_ll_rank}"
    )

    nnn1_data = calculator.get_hodge_cycle_factory_data("nnn1")
    nnn1_rank = nnn1_data["rank"]
    nnn1_coords = Matrix(ZZ, nnn1_data["coordinates"])
    print(f"Total rank of ordinary cycles of type NNN1: {nnn1_rank}")

    nnn2_data = calculator.get_hodge_cycle_factory_data("nnn2")
    nnn2_rank = nnn2_data["rank"]
    nnn2_coords = Matrix(ZZ, nnn2_data["coordinates"])
    print(f"Total rank of ordinary cycles of type NNN2: {nnn2_rank}")

    nn_data = calculator.get_hodge_cycle_factory_data("nn")
    nn_rank = nn_data["rank"]
    nn_coords = Matrix(ZZ, nn_data["coordinates"])
    print(f"Total rank of ordinary cycles of type NN: {nn_rank}")

    twisted_as2b_data = calculator.get_hodge_cycle_factory_data(
        "twisted_as2b"
    )
    twisted_as2b_rank = twisted_as2b_data["rank"]
    twisted_as2b_coords = Matrix(ZZ, twisted_as2b_data["coordinates"])
    print(
        f"Total rank of ordinary cycles of type Twisted Aoki Shioda of type 2B: {twisted_as2b_rank}"
    )

    hh_1_7_data = calculator.get_hodge_cycle_factory_data("hh_1_7")
    hh_1_7_rank = hh_1_7_data["rank"]
    hh_1_7_coords = Matrix(ZZ, hh_1_7_data["coordinates"])
    print(f"Total rank of ordinary cycles of type HH_1_7: {hh_1_7_rank}")

    twisted_hh_1_1_data = calculator.get_hodge_cycle_factory_data(
        "twisted_hh_1_1"
    )
    twisted_hh_1_1_rank = twisted_hh_1_1_data["rank"]
    twisted_hh_1_1_coords = Matrix(ZZ, twisted_hh_1_1_data["coordinates"])
    print(
        f"Total rank of ordinary cycles of type Twisted HH_1_1: {twisted_hh_1_1_rank}"
    )
    """

    blocked = block_matrix(
        [
            [
                line_coords,
                as1_coords,
                as2b_coords,
                hh_1_3_coords,
            ]
        ]
    )
    blocked_rank = blocked.rank()
    print(f"Total rank of all found cycles: {blocked_rank}")
    diag, U, V = blocked.smith_form()

    print("Blocked shape: ", blocked.nrows(), blocked.ncols())
    print("Diagonal shape: ", diag.nrows(), diag.ncols())
    print("U shape: ", U.nrows(), U.ncols())
    print("V shape: ", V.nrows(), V.ncols())
    assert U * blocked * V == diag

    """
    print("Trying to get the representatives...")
    n = blocked.nrows()
    Zn = FreeModule(ZZ, n)
    L = Zn.submodule(blocked.columns())
    Q = Zn.quotient(L)
    print(f"Quotient order: {Q.cardinality()}")

    reps = [[int(x) for x in q.lift()] for q in Q]
    with open("reps.json", "w") as f:
        json.dump({"reps": reps}, f)
    exit()

    reps = []
    for k in range(min(diag.nrows(), diag.ncols())):
        for r in range(1, diag[k, k], 1):
            reps.append([0 if i != k else r for i in range(diag.nrows())])
    # print(reps)
    reps_blocked = Matrix(ZZ, reps).T
    reps_blocked = U.inverse() * reps_blocked
    print("reps shape: ", reps_blocked.nrows(), reps_blocked.ncols())
    # print(reps_blocked)

    ag_calculator = ArtinianGoresteinCalculator(calculator)
    M = calculator.get_intersection_matrix_of_primitive_hodge_cycles()

    """

    """
    all_inters = blocked.T * M * blocked
    print(
        {
            all_inters[i, j]
            for i in range(all_inters.nrows())
            for j in range(all_inters.ncols())
        }
    )

    for j in range(reps_blocked.ncols()):
        j = reps_blocked.ncols() - 1
        curr_vec = reps_blocked[:, j]
        curr_inter = (curr_vec.T * M * curr_vec)[0, 0]
        level = 1
        print(f"Checking vector {j}. Starting intersection: {curr_inter}")
        while True:
            print(f"Current intersection: {curr_inter}")
            print(f"Searching in level {level}.")

            print("Trying to compute artinian gorestein...")
            try:
                ag_ideal = ag_calculator.get_artinian_gorestein_ideal_of(
                    curr_vec
                )
                print("COMPLETED!")
                print(curr_vec)
                print(ag_ideal)
            except:
                pass

            improved = False
            for k in signed_tuples(blocked.ncols(), level):
                for sign in [-1, 1]:
                    epsilon = blocked * Matrix(ZZ, blocked.ncols(), 1, k)
                    new_curr_vec = curr_vec + sign * epsilon
                    new_curr_inter = (new_curr_vec.T * M * new_curr_vec)[0, 0]
                    if abs(new_curr_inter) < abs(curr_inter):
                        curr_inter = new_curr_inter
                        curr_vec = new_curr_vec
                        improved = True
                        break
                    if improved:
                        break
            if not improved:
                print("NO FURTHER IMPROVEMENT...Increasing level!")
                print(vector(curr_vec))
                level += 1
                break
                continue
        print("DONE!")
        final_vec = vector(curr_vec)
        print(final_vec)
        print("Trying to compute artinian gorestein...")
        ag_calculator.get_artinian_gorestein_ideal_of(final_vec)
        print("COMPLETED!")
        exit()
        # try:
        #    ag_ideal = ag_calculator.get_artinian_gorestein_ideal_of(curr_vec)
        # except:
        #    print("Skipping this calculation...")
        #    pass
        # print("Calculated!!!")

        # print(vector(curr_vec))

    exit()
    """

    diag_entries = [diag[i, i] for i in range(min(diag.nrows(), diag.ncols()))]
    print(diag_entries)
    print(prod(diag_entries))
    print(f"Entries in the diagonal of scaled smith normal form: {set(diag_entries)}")
    print("=======================")

if 9 in degrees_to_check:
    print("Analyzing degree 9 surface...")
    X, calculator = hodge_calculator_factory.create((9, 9, 9, 9))
    K_formal = X.formal_base_field
    total_rank = calculator.get_rank_of_primitive_hodge_cycles()
    print(f"Total degree of primitive hodge cycles: {total_rank}")

    line_data = calculator.get_hodge_cycle_factory_data("lines")
    line_rank = line_data["rank"]
    line_coords = Matrix(ZZ, line_data["coordinates"])
    print(f"Total rank of lines: {line_rank}")

    as3_data = calculator.get_hodge_cycle_factory_data("as3")
    as3_rank = as3_data["rank"]
    as3_coords = Matrix(ZZ, as3_data["coordinates"])
    print(f"Total rank of aoki-shioda of type 3: {as3_rank}")

    blocked = block_matrix([[line_coords, as3_coords]])
    blocked_rank = blocked.rank()
    print(f"Total rank of all found cycles: {blocked_rank}")
    diag, _, _ = blocked.smith_form()
    diag_entries = [diag[i, i] for i in range(min(diag.nrows(), diag.ncols()))]
    print(sorted(diag_entries))
    print(f"Entries in the diagonal of scaled smith normal form: {set(diag_entries)}")
    print("=======================")

if 10 in degrees_to_check:
    print("Analyzing degree 10 surface...")
    X, calculator = hodge_calculator_factory.create((10, 10, 10, 10))
    K_formal = X.formal_base_field
    total_rank = calculator.get_rank_of_primitive_hodge_cycles()
    print(f"Total degree of primitive hodge cycles: {total_rank}")

    line_data = calculator.get_hodge_cycle_factory_data("lines")
    line_rank = line_data["rank"]
    line_coords = Matrix(ZZ, line_data["coordinates"])
    print(f"Total rank of lines: {line_rank}")

    as1_data = calculator.get_hodge_cycle_factory_data("as1")
    as1_rank = as1_data["rank"]
    as1_coords = Matrix(ZZ, as1_data["coordinates"])
    print(f"Total rank of aoki-shioda of type 1: {as1_rank}")

    blocked = block_matrix([[line_coords, as1_coords]])
    blocked_rank = blocked.rank()
    print(f"Total rank of all found cycles: {blocked_rank}")
    diag, _, _ = blocked.smith_form()
    diag_entries = {diag[i, i] for i in range(min(diag.nrows(), diag.ncols()))}
    print(f"Entries in the diagonal of scaled smith normal form: {diag_entries}")
    print("=======================")

if 11 in degrees_to_check:
    print("Analyzing degree 11 surface...")
    X, calculator = hodge_calculator_factory.create((11, 11, 11, 11))
    K_formal = X.formal_base_field
    total_rank = calculator.get_rank_of_primitive_hodge_cycles()
    print(f"Total degree of primitive hodge cycles: {total_rank}")

    line_data = calculator.get_hodge_cycle_factory_data("lines")
    line_rank = line_data["rank"]
    line_coords = Matrix(ZZ, line_data["coordinates"])
    print(f"Total rank of lines: {line_rank}")

    diag, _, _ = line_coords.smith_form()
    diag_entries = {diag[i, i] for i in range(min(diag.nrows(), diag.ncols()))}
    print(f"Entries in the diagonal of scaled smith normal form: {diag_entries}")
    print("=======================")

if 12 in degrees_to_check:
    print("Analyzing degree 12 surface...")
    X, calculator = hodge_calculator_factory.create((12, 12, 12, 12))
    K_formal = X.formal_base_field
    total_rank = calculator.get_rank_of_primitive_hodge_cycles()
    print(f"Total degree of primitive hodge cycles: {total_rank}")

    line_data = calculator.get_hodge_cycle_factory_data("lines")
    line_rank = line_data["rank"]
    line_coords = Matrix(ZZ, 72 * line_data["coordinates"])
    print(f"Total rank of lines: {line_rank}")
    print(f"Lines need to be multiplied by 72 to have integer entries.")
    # print({line_coords[i, j] for i in range(line_coords.nrows()) for j in range(line_coords.ncols())})

    as1_data = calculator.get_hodge_cycle_factory_data("as1")
    as1_rank = as1_data["rank"]
    as1_coords = Matrix(ZZ, 72 * as1_data["coordinates"])
    print(f"Total rank of aoki-shioda of type 1: {as1_rank}")
    print(f"Aoki-shioda of type 1 needs to be multiplied by 72 to have integer entries.")
    # print({as1_coords[i, j] for i in range(as1_coords.nrows()) for j in range(as1_coords.ncols())})

    as2b_data = calculator.get_hodge_cycle_factory_data("as2b")
    as2b_rank = as2b_data["rank"]
    as2b_coords = Matrix(ZZ, 72 * as2b_data["coordinates"])
    print(f"Total rank of aoki-shioda of type 2b: {as2b_rank}")
    print(f"Aoki-shioda of type 2B needs to be multiplied by 72 to have integer entries.")
    # print({as2b_coords[i, j] for i in range(as2b_coords.nrows()) for j in range(as2b_coords.ncols())})

    as3_data = calculator.get_hodge_cycle_factory_data("as3")
    as3_rank = as3_data["rank"]
    as3_coords = Matrix(ZZ, 72 * as3_data["coordinates"])
    print(f"Total rank of aoki-shioda of type 3: {as3_rank}")
    print(f"Aoki-shioda of type 3 needs to be multiplied by 72 to have integer entries.")
    # print({as3_coords[i, j] for i in range(as3_coords.nrows()) for j in range(as3_coords.ncols())})

    """
    c_data = calculator.get_hodge_cycle_factory_data("c")
    c_rank = c_data["rank"]
    c_coords = Matrix(ZZ, 72 * c_data["coordinates"])
    print(f"Total rank of exceptional cycle of type C: {c_rank}")
    print(
        f"Exceptional cycle of type C needs to be multiplied by 72 to have integer entries."
    )
    # print({c_coords[i, j] for i in range(c_coords.nrows()) for j in range(c_coords.ncols())})
    """

    cb_data = calculator.get_hodge_cycle_factory_data("cb")
    cb_rank = cb_data["rank"]
    cb_coords = Matrix(ZZ, 72 * cb_data["coordinates"])
    print(f"Total rank of exceptional cycle of type CB: {cb_rank}")
    print(f"Exceptional cycle of type CB needs to be multiplied by 72 to have integer entries.")
    # print({cb_coords[i, j] for i in range(cb_coords.nrows()) for j in range(cb_coords.ncols())})

    """
    nb_data = calculator.get_hodge_cycle_factory_data("nb")
    nb_rank = nb_data["rank"]
    nb_coords = Matrix(ZZ, 72 * nb_data["coordinates"])
    print(f"Total rank of exceptional cycle of type NB: {nb_rank}")
    print(
        f"Exceptional cycle of type NB needs to be multiplied by 72 to have integer entries."
    )
    # print({nb_coords[i, j] for i in range(nb_coords.nrows()) for j in range(nb_coords.ncols())})
    """

    # C + CB = 643
    # C + NB = 547
    # CB + NB = 643
    # CB = 643

    blocked = block_matrix(
        [
            [
                line_coords,
                as1_coords,
                as2b_coords,
                as3_coords,
                # c_coords,
                cb_coords,
                # nb_coords,
            ]
        ]
    )
    blocked_rank = blocked.rank()
    print(f"Total rank of all found cycles: {blocked_rank}")
    diag, _, _ = blocked.smith_form()
    diag_entries = {diag[i, i] for i in range(min(diag.nrows(), diag.ncols()))}
    print(f"Entries in the diagonal of scaled smith normal form: {diag_entries}")
    print("=======================")


end_time = perf_counter()
print(end_time - start_time)


# (0, 0, 0, 0, -1, -2, -1, 0, 0, 0, 0, 1, -1, -1, 0, -1, 0, -1, 1, -2, -1, 0, 0, 0, -2, 0, -1, -1, 1, 0, 2, 0, 2, 0, -1, 1, 0, 1, -1, 1, 1, 1, 1, 1, 1, -1, 0, -1, -1, 0, 1, 2, 2, 1, 0, 0, -1, 0, 0, 0, 1, 0, -1, -2, 0, 0, 1, 1, -2, -1, -1, 1, 0, 0, 1, 1, 0, -2, -1, 1, 0, 1, 0, -1, -2, -1, 1, -2, 0, 0, 0, 0, 0, -1, 1, 1, -1, -1, 0, 0, -1, 1, 0, 0, 0, 4, -1, -3, -1, -1, 0, -4, 9, 0, 1, 1, 0, 0, -1, 1, -1, -2, 3, 2, 1, 3, 4, 1, 1, 1, 1, 0, 2, 2, 1, 2, -1, 1, -1, 2, 2, 2, -1, -10, 1, 1, 2, 2, 2, 2, -2, 2, 1, -9, -1, -1, 0, 2, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 1, 1, 1, 3, 1, 0, 1)
