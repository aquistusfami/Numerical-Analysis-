import numpy as np

from backend.utils.helpers import zero_small


def _matrix_norm(A, norm_type):
    aliases = {
        "1": (1, "1"),
        1: (1, "1"),
        "inf": (np.inf, "infinity"),
        "infinity": (np.inf, "infinity"),
        np.inf: (np.inf, "infinity"),
    }
    try:
        order, normalized_name = aliases[norm_type]
    except (KeyError, TypeError):
        raise ValueError("Loại chuẩn phải là chuẩn 1 hoặc chuẩn vô cùng.")
    return np.linalg.norm(A, order), order, normalized_name


def newton_inverse(
    A,
    tol=1e-5,
    max_iter=100,
    x0_method=None,
    norm_type="infinity",
):
    """Xấp xỉ A^(-1) bằng lặp tựa Newton với chặn sai số tiên nghiệm."""
    A = np.asarray(A, dtype=float)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("A không phải ma trận vuông.")
    if not np.all(np.isfinite(A)):
        raise ValueError("Ma trận A phải chỉ chứa các số hữu hạn.")
    if not np.isfinite(tol) or tol <= 0:
        raise ValueError("Sai số epsilon phải là một số dương.")
    if isinstance(max_iter, bool) or not isinstance(max_iter, (int, np.integer)) or max_iter < 0:
        raise ValueError("Số lần lặp tối đa N phải là số nguyên không âm.")

    n = A.shape[0]
    identity = np.identity(n)
    A_transpose = A.T

    norm_A, norm_order, normalized_norm_type = _matrix_norm(A, norm_type)
    norm_AT = np.linalg.norm(A_transpose, norm_order)
    if norm_A == 0 or norm_AT == 0:
        raise ValueError("Không thể chọn X₀ vì chuẩn của A hoặc Aᵀ bằng 0.")

    X0 = A_transpose / (norm_A * norm_AT)
    G0 = identity - A @ X0
    p = np.linalg.norm(G0, norm_order)
    if normalized_norm_type == "infinity":
        contraction_components = np.sum(np.abs(G0), axis=1)
        contraction_component_type = "row_sums"
    else:
        contraction_components = np.sum(np.abs(G0), axis=0)
        contraction_component_type = "column_sums"
    if not np.isfinite(p) or p >= 1:
        raise ValueError(
            f"Không bảo đảm hội tụ vì ||G₀|| = {p:.6g} >= 1 "
            f"theo chuẩn {'∞' if normalized_norm_type == 'infinity' else '1'}."
        )

    # Chỉ dùng nghịch đảo chính xác để báo sai số tuyệt đối, không tham gia phép lặp.
    try:
        exact_inverse = np.linalg.inv(A)
    except np.linalg.LinAlgError as exc:
        raise ValueError("Ma trận A suy biến, không có ma trận nghịch đảo.") from exc

    norm_X0 = np.linalg.norm(X0, norm_order)
    tolerance_threshold = tol * (1 - p) / norm_X0

    X = X0.copy()
    G = G0.copy()
    k = 0
    p_power = p

    def iteration_row():
        error_bound = norm_X0 * p_power / (1 - p)
        return {
            "k": k,
            "x_k": X.copy(),
            "g_k": G.copy(),
            "p_power": p_power,
            "estimated_error": error_bound,
            "absolute_error": np.linalg.norm(exact_inverse - X, norm_order),
            "residual_norm": np.linalg.norm(identity - A @ X, norm_order),
        }

    iterations_data = [iteration_row()]

    while p_power > tolerance_threshold and k < max_iter:
        X = X + X @ G
        G = G @ G
        k += 1
        p_power *= p_power
        iterations_data.append(iteration_row())

    converged = p_power <= tolerance_threshold
    status = "success" if converged else "max_iterations"
    return {
        "status": status,
        "inverse": zero_small(X, 1e-15),
        "iterations": k,
        "iterations_data": iterations_data,
        "contraction_coefficient": p,
        "contraction_components": contraction_components,
        "contraction_component_type": contraction_component_type,
        "norm_used": normalized_norm_type,
        "x0_label": (
            f"X₀ = Aᵀ / (||A||{'∞' if normalized_norm_type == 'infinity' else '₁'}"
            f"·||Aᵀ||{'∞' if normalized_norm_type == 'infinity' else '₁'})"
        ),
        "initial_matrix": X0,
        "initial_residual": G0,
        "norm_X0": norm_X0,
        "tolerance": tol,
        "tolerance_threshold": tolerance_threshold,
        "error_bound": iterations_data[-1]["estimated_error"],
        "absolute_error": iterations_data[-1]["absolute_error"],
        "check_matrix": A @ X,
    }
