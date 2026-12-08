from src.hodge_calculator.hodge_calculator_factory import HodgeCalculatorFactory

import numpy as np
from matplotlib import pyplot as plt
import math

import math
import numpy as np
import matplotlib.pyplot as plt


def plot_matrix_clouds_2d(
    matrices, labels=None, n_iter=5, oversampling=10, seed=0, point_size=8, alpha=0.65
):
    """
    Plot the column vectors of several integer matrices in a
    shared two-dimensional PCA projection.

    Parameters
    ----------
    matrices : list
        List of Sage matrices or other integer matrices.
        All matrices must have the same number of rows.

    labels : list of str, optional
        Names to use in the legend.

    n_iter : int
        Number of power iterations for randomized SVD.

    oversampling : int
        Extra dimensions used in the randomized approximation.

    seed : int
        Random seed for reproducibility.

    point_size : float
        Size of the plotted points.

    alpha : float
        Point transparency.

    Returns
    -------
    points : ndarray, shape (total_columns, 2)
        Projected coordinates, in the same matrix/column order
        as the input.

    explained : ndarray, shape (2,)
        Approximate percentage of total squared spread captured
        by each component.
    """

    matrices = list(matrices)

    if not matrices:
        raise ValueError("The list of matrices cannot be empty.")

    # Support both Sage matrices and NumPy arrays.
    def shape_of(A):
        if hasattr(A, "nrows"):
            return A.nrows(), A.ncols()
        return A.shape

    shapes = [shape_of(A) for A in matrices]

    n = shapes[0][0]

    if any(rows != n for rows, cols in shapes):
        raise ValueError(
            "All matrices must have the same number of rows " "to share a PCA projection."
        )

    if any(cols == 0 for rows, cols in shapes):
        raise ValueError("Every matrix must have at least one column.")

    total_cols = sum(cols for rows, cols in shapes)

    if n < 2 or total_cols < 2:
        raise ValueError("At least two rows and two total columns are needed.")

    if labels is None:
        labels = [f"Matrix {i + 1}" for i in range(len(matrices))]
    elif len(labels) != len(matrices):
        raise ValueError("The number of labels must match the matrices.")

    # ---------------------------------------------------------
    # 1. Compute the global mean exactly, using integer arithmetic.
    # ---------------------------------------------------------

    row_sums = [
        sum(int(A[i, j]) for A, (_, m) in zip(matrices, shapes) for j in range(m))
        for i in range(n)
    ]

    # If mu is the global mean column vector, then
    #
    # total_cols * (A[:,j] - mu)
    #     = total_cols * A[:,j] - row_sums.
    #
    # This avoids floating-point errors when centering huge integers.

    def centered_integer(A, i, j):
        return total_cols * int(A[i, j]) - row_sums[i]

    # Find a common scale for every matrix.
    max_bits = 0

    for A, (_, m) in zip(matrices, shapes):
        for i in range(n):
            for j in range(m):
                x = centered_integer(A, i, j)
                max_bits = max(max_bits, abs(x).bit_length())

    # ---------------------------------------------------------
    # 2. Handle the case where all columns are identical.
    # ---------------------------------------------------------

    if max_bits == 0:
        points = np.zeros((total_cols, 2))
        explained = np.zeros(2)

    else:
        # Scale the centered entries before converting to floats.
        # This reduces the risk of overflow for enormous integers.
        shift = max(0, max_bits - 53)

        def scaled_float(x):
            if x == 0:
                return 0.0

            mantissa = float(abs(x) >> shift)
            value = math.ldexp(mantissa, shift - max_bits)

            return value if x > 0 else -value

        # -----------------------------------------------------
        # 3. Build one common centered data matrix.
        # -----------------------------------------------------

        # Each column is one point.
        # Different matrices occupy consecutive column blocks.
        B = np.empty((n, total_cols), dtype=np.float64)

        start = 0

        for A, (_, m) in zip(matrices, shapes):
            for i in range(n):
                for j in range(m):
                    B[i, start + j] = scaled_float(centered_integer(A, i, j))

            start += m

        # -----------------------------------------------------
        # 4. Randomized SVD, without scikit-learn.
        # -----------------------------------------------------

        def randomized_svd_2d(A):
            n_rows, n_cols = A.shape
            k = min(2 + oversampling, n_rows, n_cols)

            rng = np.random.default_rng(seed)
            Omega = rng.standard_normal((n_cols, k))

            # Randomized range finder.
            Y = A @ Omega
            Q, _ = np.linalg.qr(Y, mode="reduced")

            # Stable power iterations.
            for _ in range(n_iter):
                Z = A.T @ Q
                Z, _ = np.linalg.qr(Z, mode="reduced")

                Y = A @ Z
                Q, _ = np.linalg.qr(Y, mode="reduced")

            # Perform SVD on the smaller matrix.
            C = Q.T @ A
            Uhat, s, Vt = np.linalg.svd(C, full_matrices=False)

            return s[:2], Vt[:2, :]

        s, Vt = randomized_svd_2d(B)

        # The projected coordinates of the columns.
        points = (s[:, None] * Vt).T

        total_spread = np.sum(B * B)

        explained = 100 * s**2 / total_spread if total_spread > 0 else np.zeros(2)

    # ---------------------------------------------------------
    # 5. Plot every matrix in the same coordinate system.
    # ---------------------------------------------------------

    fig, ax = plt.subplots(figsize=(9, 7))

    start = 0

    for A, (_, m), label in zip(matrices, shapes, labels):
        end = start + m

        ax.scatter(
            points[start:end, 0],
            points[start:end, 1],
            s=point_size,
            alpha=alpha,
            label=label,
            rasterized=True,
        )

        start = end

    ax.set_xlabel(f"PC1 ({explained[0]:.2f}% of squared spread)")
    ax.set_ylabel(f"PC2 ({explained[1]:.2f}% of squared spread)")
    ax.set_title("Shared PCA projection of matrix columns")

    ax.axhline(0, color="gray", linewidth=0.5, alpha=0.5)
    ax.axvline(0, color="gray", linewidth=0.5, alpha=0.5)

    ax.legend()
    ax.set_aspect("equal", adjustable="datalim")

    plt.tight_layout()
    plt.show()

    return points, explained


factory = HodgeCalculatorFactory()

d = 8

if d == 6:
    X, calculator = factory.create((6, 6, 6, 6))
    lines = calculator.get_hodge_cycle_factory_data("lines")["coordinates"]
    as1 = calculator.get_hodge_cycle_factory_data("as1")["coordinates"]
    as3 = calculator.get_hodge_cycle_factory_data("as3")["coordinates"]
    bb = calculator.get_hodge_cycle_factory_data("bb")["coordinates"]
    pairs = [(lines, "Lines"), (as1, "AS1"), (as3, "AS3"), (bb, "BB")]
    selection = [0, 1, 3]
    points, explained = plot_matrix_clouds_2d(
        [pairs[i][0] for i in selection],
        labels=[pairs[i][1] for i in selection],
        point_size=32,
        alpha=0.5,
        seed=553,
    )
elif d == 8:
    X, calculator = factory.create((8, 8, 8, 8))
    lines = calculator.get_hodge_cycle_factory_data("lines")["coordinates"]
    as1 = calculator.get_hodge_cycle_factory_data("as1")["coordinates"]
    as2b = calculator.get_hodge_cycle_factory_data("as2b")["coordinates"]
    hh = calculator.get_hodge_cycle_factory_data("hh_1_3")["coordinates"]
    pairs = [(lines, "Lines"), (as1, "AS1"), (as2b, "AS2b"), (hh, "HH")]
    selection = [0, 1, 2, 3]
    points, explained = plot_matrix_clouds_2d(
        [pairs[i][0] for i in selection],
        labels=[pairs[i][1] for i in selection],
        point_size=32,
        alpha=0.5,
        seed=112234,
    )
