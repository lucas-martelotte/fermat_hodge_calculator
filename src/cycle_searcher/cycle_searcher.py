from src.utils.json_manager import JsonManager
from src.hodge_calculator import HodgeCalculator
from src.utils.sage_imports import binomial
from itertools import combinations, product, islice
from typing import Generator
from math import gcd


class CycleSearcher(JsonManager):
    def __init__(
        self,
        calculator: HodgeCalculator,
        level: int,
        old_values: tuple[int, ...],
        new_value: int,
        default_value: int = 0,
        max_number_of_chunks: int = 1000,
        min_chunk_size: int = 10000,
    ) -> None:
        self.level = level
        self.new_value = new_value
        self.old_values = old_values
        self.default_value = default_value
        self.size = calculator.get_rank_of_primitive_hodge_cycles()
        self.chunk_size = max(
            min_chunk_size,
            (
                binomial(self.size, level)
                * level
                * (2 * len(old_values)) ** (level - 1)
            )
            // (max_number_of_chunks + 1),
        )
        savepath = calculator.savepath + "/cycle_search/"
        super().__init__(savepath)

    def slice_generator(self) -> Generator[list[tuple[int, ...]], None, None]:
        tuple_generator = self._tuple_generator()
        while chunk := list(islice(tuple_generator, self.chunk_size)):
            yield chunk

    def _tuple_generator(self) -> Generator[tuple[int, ...], None, None]:
        """
        For each combination of `level` indexes in [0, size-1],
        and for each sequence of `level` values drawn from `old_values`
        (with repetition) containing `new_value` at least once,
        yield a tuple of length `size` where the chosen indexes are filled
        with the sequence and all other positions hold `default_value`.
        Signs are also included; the first non-default value is always >= 0.
        The length of the generator is
        = binomial(size, level) * level * (2 * len(old_values)) ** (level-1)
        """
        old_values, new_value = self.old_values, self.new_value
        size, level = self.size, self.level
        default_value = self.default_value
        assert 1 <= level <= size
        assert len(old_values) == len(set(old_values))  # distinct elements
        assert new_value not in old_values
        values = tuple(list(old_values) + [new_value])
        assert all(v >= 0 for v in values)
        assert default_value not in values
        base = [default_value] * size
        for index_combo in combinations(range(size), level):
            for value_seq in product(values, repeat=level):
                for signs in product([-1, 1], repeat=level):
                    if new_value not in value_seq:
                        continue
                    if signs[0] < 0:
                        continue
                    if gcd(*value_seq) != 1:
                        continue  # only primitive tuples!
                    t = base.copy()
                    for idx, val, sign in zip(index_combo, value_seq, signs):
                        t[idx] = val * sign
                    yield tuple(t)
