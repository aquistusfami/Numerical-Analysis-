import numpy as np


def danilevsky_algorithm(A, tol=1e-12):
    """Đưa A về dạng Frobenius bằng các phép biến đổi đồng dạng."""
    A = np.asarray(A, dtype=complex)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("Ma trận đầu vào phải là ma trận vuông.")
    if A.shape[0] == 0:
        raise ValueError("Ma trận đầu vào không được rỗng.")
    if not np.all(np.isfinite(A)):
        raise ValueError("Ma trận đầu vào phải chỉ chứa các số hữu hạn.")
    if tol <= 0:
        raise ValueError("Sai số kiểm tra pivot phải là số dương.")

    n = A.shape[0]
    current = A.copy()
    transition = np.eye(n, dtype=complex)
    steps = [{
        "type": "initial",
        "desc": "Ma trận A ban đầu.",
        "k": n,
        "matrix": current.copy(),
        "P": transition.copy(),
    }]

    for row_k in range(n - 1, 0, -1):
        row_k_minus_1 = row_k - 1
        k_math = row_k + 1
        pivot = current[row_k, row_k_minus_1]

        if abs(pivot) <= tol:
            candidates = [
                j for j in range(row_k_minus_1)
                if abs(current[row_k, j]) > tol
            ]
            if not candidates:
                raise ValueError(
                    f"Gặp trường hợp tách khối tại k={k_math}; "
                    "phiên bản Danielevski này chưa xử lý tách khối."
                )

            swap_col = max(candidates, key=lambda j: abs(current[row_k, j]))
            permutation = np.eye(n, dtype=complex)
            permutation[:, [swap_col, row_k_minus_1]] = permutation[
                :, [row_k_minus_1, swap_col]
            ]
            current = permutation @ current @ permutation
            transition = transition @ permutation
            pivot = current[row_k, row_k_minus_1]
            steps.append({
                "type": "permutation",
                "desc": (
                    f"k={k_math}: pivot bằng 0, đổi hàng và cột "
                    f"{swap_col + 1} với {row_k_minus_1 + 1}."
                ),
                "k": k_math,
                "pivot": pivot,
                "swap_indices": [swap_col, row_k_minus_1],
                "C": permutation.copy(),
                "matrix": current.copy(),
                "P": transition.copy(),
            })

        M = np.eye(n, dtype=complex)
        M[row_k_minus_1, :] = current[row_k, :]

        M_inv = np.eye(n, dtype=complex)
        for j in range(n):
            if j == row_k_minus_1:
                M_inv[row_k_minus_1, j] = 1 / pivot
            else:
                M_inv[row_k_minus_1, j] = -current[row_k, j] / pivot

        next_matrix = M @ current @ M_inv
        transition = transition @ M_inv
        steps.append({
            "type": "transformation",
            "desc": f"k={k_math}: A_next = M A_current M^(-1).",
            "k": k_math,
            "pivot": pivot,
            "M": M.copy(),
            "M_inv": M_inv.copy(),
            "matrix": next_matrix.copy(),
            "P": transition.copy(),
        })
        current = next_matrix

    frobenius = current
    char_poly = np.concatenate(([1.0 + 0j], -frobenius[0, :]))
    eigenvalues = np.roots(char_poly)
    frobenius_eigenvectors = []
    eigenvectors = []

    powers = np.arange(n - 1, -1, -1)
    for eigenvalue in eigenvalues:
        y = np.power(eigenvalue, powers).reshape(n, 1)
        u = transition @ y
        frobenius_eigenvectors.append(y)
        eigenvectors.append(u)

    similarity_residual = np.linalg.norm(
        A @ transition - transition @ frobenius,
        ord=np.inf,
    )

    return {
        "status": "success",
        "eigenvalues": np.asarray(eigenvalues),
        "frobenius_eigenvectors": frobenius_eigenvectors,
        "eigenvectors": eigenvectors,
        "frobenius_matrix": frobenius,
        "transition_matrix": transition,
        "char_poly": char_poly,
        "similarity_residual": similarity_residual,
        "steps": steps,
    }
