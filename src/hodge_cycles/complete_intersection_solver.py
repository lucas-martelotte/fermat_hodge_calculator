from src.diagonal_variety import EvenDimensionalDiagonalVariety
from src.utils.sage_imports import (
    PolynomialQuotientRingElement,
    MPolynomial_element,
    Matrix,
    vector,
    prod,
    block_matrix,
)
from src.utils.auxiliary import get_all_sums_equal_to_d


class CompleteIntersectionSolver:
    def __init__(self, variety: EvenDimensionalDiagonalVariety):
        self.variety = variety

    def solve(
        self, f1: MPolynomial_element, f2: MPolynomial_element
    ) -> tuple[MPolynomial_element, MPolynomial_element] | None:
        """
        Given two homogeneous polynomials f1, f2 of degree d1, d2
        respectively, tries to find homogeneous polynomials g1, g2
        of degree e1 = d-d1, e2 = d-d2, respectively, where d is
        the degree of the diagonal variety, such that
        f1*g1 + f2*g2 = F, where F is the
        defining polynomial of the diagonal variety.
        """
        ws, xs = self.variety.weights, self.variety.polynomial_variables
        mon_deg = lambda p, xi: p.monomials()[0].degree(xi)
        deg = lambda p: sum(mon_deg(p, xi) ** wi for xi, wi in zip(xs, ws))
        exp_to_mon = lambda e: prod(xi**ei for xi, ei in zip(xs, e))
        mon_coeff = lambda p, e: p.monomial_coefficient(e)
        d1, d2, d = deg(f1), deg(f2), self.variety.degree
        e1, e2 = d - d1, d - d2
        e1_exps = get_all_sums_equal_to_d(list(ws), e1)
        e2_exps = get_all_sums_equal_to_d(list(ws), e2)
        d_exps = get_all_sums_equal_to_d(list(ws), d)
        e1_mons = [exp_to_mon(e) for e in e1_exps]
        e2_mons = [exp_to_mon(e) for e in e2_exps]
        d_mons = [exp_to_mon(e) for e in d_exps]
        K, F = self.variety.base_field, self.variety.defining_polynomial
        g1_raw_mat = [[mon_coeff(f1 * m, e) for m in e1_mons] for e in d_mons]
        g2_raw_mat = [[mon_coeff(f2 * m, e) for m in e2_mons] for e in d_mons]
        g1_mat = Matrix(K, len(d_mons), len(e1_mons), g1_raw_mat)
        g2_mat = Matrix(K, len(d_mons), len(e2_mons), g2_raw_mat)
        # c_mat = Matrix(K, len(d_mons), 1, [-mon_coeff(F, e) for e in d_mons])
        # full_mat = block_matrix([[g1_mat, g2_mat, c_mat]])
        # print(full_mat.rank())
        # print(len(d_mons), len(e1_mons) + len(e2_mons) + 1)
        # sol = full_mat.right_kernel()
        # print(sol)
        # raise Exception()
        full_mat = block_matrix([[g1_mat, g2_mat]])
        F_vec = Matrix(K, len(d_mons), 1, [mon_coeff(F, e) for e in d_mons])
        sol = list(vector(full_mat.solve_right(F_vec)))
        g1_coeffs, g2_coeffs = sol[: len(e1_mons)], sol[len(e1_mons) :]
        g1 = sum([ci * mi for ci, mi in zip(g1_coeffs, e1_mons)])
        g2 = sum([ci * mi for ci, mi in zip(g2_coeffs, e2_mons)])
        return g1, g2  # type: ignore
