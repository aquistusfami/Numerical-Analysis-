import numpy as np

from backend.numerical_methods.linear_algebra.direct.gauss_elimination import gauss_elimination


def gauss_inverse(A, tol=1e-15):
    """Tính A^-1 bằng cách giải hệ AX = I bằng khử Gauss."""
    A = np.asarray(A, dtype=float)

    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("Ma trận A phải là ma trận vuông để tính ma trận nghịch đảo.")

    result = gauss_elimination(A, np.eye(A.shape[0]), tol=tol)
    if result["status"] != "unique_solution":
        raise ValueError("Ma trận A không khả nghịch, không thể tính ma trận nghịch đảo.")

    return {
        "inverse": result["solution"],
        "steps": result["steps"],
        "backward_steps": result["backward_steps"],
        "num_vars": A.shape[0],
    }
