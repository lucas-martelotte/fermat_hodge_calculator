from math import gcd


class FormalElement:
    def __init__(self, coeffs: dict[int, int], mod: int) -> None:
        self.coeffs = coeffs
        self.mod = mod

    def reduce_mod_lines(self) -> "FormalElement":
        x_line = lambda x: tuple(sorted([x, (-x) % self.mod]))
        lines = {x_line(x) for x in self.coeffs}
        new_coeffs: dict[int, int] = {}
        for x1, x2 in lines:
            if 2 * x1 == self.mod:
                continue  # Remove all the halfs
            y1, y2 = self.coeffs.get(x1, 0), self.coeffs.get(x2, 0)
            if y1 >= 0 and y2 < 0:
                y1, y2 = y1 - y2, 0
            elif y1 < 0 and y2 >= 0:
                y1, y2 = 0, y2 - y1
            elif y1 < 0 and y2 < 0:
                y1, y2 = -y2, -y1
                u = min(y1, y2)
                y1, y2 = y1 - u, y2 - u
            else:  # both are non-negative
                u = min(y1, y2)
                y1, y2 = y1 - u, y2 - u
            new_coeffs[x1] = y1
            new_coeffs[x2] = y2
        return FormalElement(new_coeffs, self.mod)

    def divideby(self, d: int) -> "FormalElement":
        new_coeffs: dict[int, int] = {}
        for x, y in self.coeffs.items():
            assert y % d == 0
            new_coeffs[x] = y // d
        return FormalElement(new_coeffs, self.mod)

    def raiseby(self, d: int) -> "FormalElement":
        new_mod = self.mod * d
        new_coeffs = {(x * d) % new_mod: y for x, y in self.coeffs.items()}
        return FormalElement(new_coeffs, new_mod)

    def __add__(self, other: "FormalElement") -> "FormalElement":
        assert self.mod == other.mod
        new_coeffs: dict[int, int] = {}
        new_coeffs.update(self.coeffs)
        for x, y in other.coeffs.items():
            if x not in new_coeffs:
                new_coeffs[x] = y
            else:
                new_coeffs[x] += y
        return FormalElement(new_coeffs, self.mod)

    def __mul__(self, other: "FormalElement | int") -> "FormalElement":
        if isinstance(other, int):
            return FormalElement(
                {x: other * y for x, y in self.coeffs.items()}, self.mod
            )
        new_coeffs: dict[int, int] = {}
        if self.mod == other.mod:
            m = self.mod
            for x1, y1 in self.coeffs.items():
                for x2, y2 in other.coeffs.items():
                    x3, y3 = (x1 * x2) % m, y1 * y2
                    if x3 != 0:
                        if x3 not in new_coeffs:
                            new_coeffs[x3] = y3
                        else:
                            new_coeffs[x3] += y3
            return FormalElement(new_coeffs, m)
        elif gcd(self.mod, other.mod) == 1:
            new_mod = self.mod * other.mod
            for x1, y1 in self.coeffs.items():
                for x2, y2 in other.coeffs.items():
                    y3 = y1 * y2
                    x3 = [
                        k
                        for k in range(new_mod)
                        if k % self.mod == x1 and k % other.mod == x2
                    ][0]
                    if x3 not in new_coeffs:
                        new_coeffs[x3] = y3
                    else:
                        new_coeffs[x3] += y3
            return FormalElement(new_coeffs, new_mod)
        else:
            raise Exception("Invalid multiplication.")

    def __rmul__(self, other: "FormalElement | int") -> "FormalElement":
        return self.__mul__(other)

    def __repr__(self) -> str:
        coeff_list_positive: list[int] = []
        coeff_list_negative: list[int] = []
        for x, y in self.coeffs.items():
            if y > 0:
                coeff_list_positive.extend([x] * y)
            elif y < 0:
                coeff_list_negative.extend([x] * (-y))
        coeff_pos = tuple(sorted(coeff_list_positive))
        coeff_neg = tuple(sorted(coeff_list_negative))
        return f"{coeff_pos} - {coeff_neg} (mod {self.mod})"


class FormalTuple(FormalElement):
    def __init__(self, tup: tuple[int, ...], mod: int) -> None:
        coeffs: dict[int, int] = {}
        for t in tup:
            t_mod = t % mod
            if t_mod not in coeffs:
                coeffs[t_mod] = 1
            else:
                coeffs[t_mod] += 1
        super().__init__(coeffs, mod)


class FormalInt(FormalTuple):
    def __init__(self, d: int, mod: int) -> None:
        super().__init__((d,), mod)


from src.utils.auxiliary import positive_divisors, coprimes
from src.utils.sage_imports import euler_phi, factor, prod
from sympy import primerange

phi = lambda x: int(euler_phi(x))


def primal_divisors(m: int) -> frozenset[int]:
    primes: list[int] = [p for p in primerange(m + 1) if m % p == 0 and p != 2]  # type: ignore
    if m % 2 == 0:
        if m % 4 == 2:
            primes.append(2)
        else:
            primes.append(4)
    return frozenset(primes)


def prime_divisors(m: int) -> frozenset[int]:
    primes: list[int] = [p for p in primerange(m + 1) if m % p == 0]  # type: ignore
    return frozenset(primes)


def tau_element(m: int, d: int, a: int) -> FormalElement:
    assert m % d == 0
    new_mod = m // d
    gcdma = gcd(m, a)
    if d % gcdma != 0:
        return FormalElement({}, m // d)
    output: FormalElement = FormalInt((a // gcdma) % new_mod, new_mod)
    # print("We have...")
    # print(m, d, a, gcdma)
    # print((phi(m // gcdma) // phi(m // d)))
    output = output * (phi(m) // phi(m // gcdma))
    for p in prime_divisors(d // gcdma):
        if new_mod % p == 0:
            continue
        output = output * FormalTuple((1, pow(-p, -1, new_mod)), new_mod)
    return output


def tau(d: int, t: FormalElement) -> FormalElement:
    coeffs, m = t.coeffs, t.mod
    assert m % d == 0
    output: FormalElement = FormalElement({}, m // d)
    for x, y in coeffs.items():
        output = output + y * tau_element(m, d, x)
    return output


def primitive_root(m: int) -> int:
    G, G_size = coprimes(m), phi(m)
    for k in G:
        if len({pow(k, t, m) for t in range(G_size)}) == G_size:
            return k
    raise Exception("Unexpected error.")


def chi(q: int) -> FormalElement:
    assert q % 4 != 2  # Cannot have order exactly two
    terms: list[FormalElement] = []
    for p in primal_divisors(q):
        g = primitive_root(p)
        a_p = phi(p) // 2 if p % 2 == 1 else 1
        curr_tup = tuple(pow(g, i, p) for i in range(a_p))
        terms.append(FormalTuple(curr_tup, p))
    assert len(terms) != 0
    # print(terms)
    primitive_part = terms[0]
    for term in terms[1:]:
        primitive_part = primitive_part * term
    # print("primitive", q, primitive_part)
    parts: dict[int, FormalElement] = {1: primitive_part}
    for d in positive_divisors(q, proper=True):
        if d == 1:  # We already have this one
            continue
        d_part = FormalElement({}, q // d)
        for h in positive_divisors(d, proper=True):
            if h == d:
                continue
            d_part = d_part + tau(d, parts[h])
        # print(f"Computing the {d} part of zeta_{q}")
        # print(d_part.reduce_mod_lines())
        d_part = (-1) * d_part.reduce_mod_lines().divideby(phi(d)).raiseby(d)
        parts[d] = d_part
    output = FormalElement({}, q)
    for part in parts.values():
        output = output + part
    output = output.reduce_mod_lines()
    return output


all_exceptional: set[int] = set()
for m in range(2, 420):
    Q = prod(q for q in primal_divisors(m) if q != 2)
    exceptional_idxs: list[int] = []
    for q in positive_divisors(Q):
        if q % 4 == 2:  # Here, 4 is considered a prime, not 2
            continue
        if q == 1:  # Come on, this one must be non-important
            continue
        # Modified mobius can't be zero, but can be -1
        if len(primal_divisors(q)) % 2 == 1:
            continue  # Modified mobius is -1
        exceptional_idxs.append(q)
    new_idxs = [q for q in exceptional_idxs if q not in all_exceptional]
    for new_idx in new_idxs:
        all_exceptional.add(new_idx)
    # if new_idxs != []:
    #    print(m, new_idxs, factor(m))
    #    print("\t", [chi(q) for q in new_idxs])

exceptional_tuples = [chi(q) for q in all_exceptional]
for tup in exceptional_tuples:
    print(tup)

"""




























class AokiData:
    def __init__(self, m: int) -> None:
        self.m = m
        self.Q = m if m % 4 != 0 else 2 * m
        self.factors = dict(factor(m))
        prime_divs = set(self.factors.keys())
        self.P = prime_divs if m % 4 != 0 else prime_divs.union({4})
        mfs = self.factors

        e: dict[int, int] = {x: y for x, y in mfs.items() if x != 2}
        e[2] = mfs[2] if m % 8 == 0 else 0
        e[4] = 1 if m % 8 == 4 else 0
        self.e = e

        d: dict[int, int] = {x: phi(x ** e[x]) for x in mfs if x != 2}
        d[4] = phi(4 ** e[4])
        d[2] = max(1, 2 ** (e[2] - 2))
        self.d = d

        # This one is only defined for p with e[p] > 0 (?), except 2
        # dpr = {x: d[x] if e[x] == 1 else 2 * x for x in mfs if x != 2}
        # d_prime[4] = phi(4 ** e[4])
        # d_prime[2] = max(1, 2 ** (e[2] - 2))
        # self.d = d

        # self.modmobius = (-1) ** len(self.P) if set(e.values()) == {1} else 0


m = 12
# mdata = AokiData(m)
# for q in positive_divisors(m):
# if q != 12:
#    continue
#    q_data = AokiData(q)
#    print(q, q_data.d)


# Divisors of 12: 3, 4
# Tuple for p = 3. Primitive root mod 3: 2; a3(12) = phi(3)/2 = 1
t3 = FormalTuple((1, 2), 12)
# Tuple for p = 4. Primitive root mod 4: 3; a4(12) = phi(4)/2 = 1
t4 = FormalTuple((1, 3), 12)
primitive_part = FormalTuple((1, 5, 7, 11), 12)


# assert all(dp % 2 == 0 for dp in d.values())
# a: dict[int, int] = {p: dp // 2 for p, dp in d.items()}
# prim_part = FormalTuple()

"""
