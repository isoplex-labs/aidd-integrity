# Disclosure Packet 10 — JAX / XLA (Smooth Polar-Factor SVD AD, `betainc` Boundary & `linalg.norm` Scaling)

- **Repository**: `https://github.com/jax-ml/jax`
- **Verified Revision**: `0.12.2` (`8c650df5d5191a1da0d705e1ec5c27dff37bbbe3`)
- **Atlas IDs**: `NC-519` (`HIGH`, `C4/M11`), `NC-520` (`MEDIUM`, `C4/M11`), `NC-521` (`MEDIUM`, `C4/M11`)
- **Source Locations**: `jax/_src/lax/linalg.py:2398-2418`; `jax/_src/lax/special.py:194-198, 348-371, 675-678`; `jax/_src/numpy/linalg.py:1281-1285`
- **Upstream Tracker Status (verified 2026-12-31)**: `0` matching open issues or pull requests (18/18 sparse `.at`/segment reduction controls passed cleanly).

## Summary

Three differentiable numerical edge-case defects affecting SE(3) molecular alignment and scientific computing workloads:

1. **Smooth polar rotation factor $Q = U V^\top$ yields `NaN` gradients at repeated singular values (`NC-519`)**: In differentiable Kabsch/SE(3) alignment on $\mathrm{GL}_n^+$, $Q(A) = A(A^\top A)^{-1/2}$ is smooth and uniquely defined even when $A$ has repeated positive singular values (e.g., identity or isotropic conformer covariance). Differentiating via standard SVD JVP/VJP divides by $s_i^2 - s_j^2 = 0$, returning `NaN` across `grad`, `vjp`, `jvp`, and `jit(grad)`.
2. **`jax.scipy.special.betainc` boundary derivative evaluates `0 * (-inf) = NaN` (`NC-520`)**: At smooth finite boundary limits $(a=1, x=0)$ (exact derivative $b$) and $(b=1, x=1)$ (exact derivative $a$), evaluating `(a - 1) * log(x) + (b - 1) * log(1 - x)` produces `NaN`.
3. **`jnp.linalg.norm` lacks max-magnitude scaling (`NC-521`)**: Squaring entries directly causes representable `float32`/`float64` vectors (`[3e-30, 4e-30]` and `[3e30, 4e30]` in `float32`; `[3e-200, 4e-200]` and `[3e200, 4e200]` in `float64`) to underflow to `0.0` (`grad = [+inf, +inf]`) or overflow to `+inf` (`grad = [0.0, 0.0]`).

## Quantitative Verification (`x64` enabled where applicable)

- **`NC-519`**: On 3D Kabsch alignment with $\operatorname{diag}(D) = [1, 1, 1]$ and $[2, 2, 3]$, `grad`/`vjp`/`jvp`/`jit(grad)` return `NaN` vs exact analytic derivatives `1.0` and `0.5` (central FD `0.99999999995` and `0.499999999994`). Differentiating the polar factor via the Sylvester equation $H\Omega + \Omega H = Q^\top dA - dA^\top Q$ ($H = Q^\top A$, $dQ = Q\Omega$) restores exact `1.0` and `0.5` across all 4 AD modes.
- **`NC-520`**: `betainc(1, 3, 0.0)` and `betainc(4, 1, 1.0)` return `NaN` gradients instead of exact `3.0` and `4.0`.
- **`NC-521`**: `float32` `norm([3e-30, 4e-30])` returns `0.0` (`grad=[inf, inf]`) vs exact `5e-30` (`[0.6, 0.8]`); max-scaling $m = \operatorname{stop\_gradient}(\max|u|)$ restores both norm and gradient to machine precision (`<2e-7` in `fp32`, `<3e-15` in `fp64`).

## Minimal Verified Patch Direction

1. Provide a dedicated smooth polar-factor primitive or `custom_jvp` using the Sylvester equation $H\Omega + \Omega H = Q^\top dA - dA^\top Q$ (which depends only on $s_i + s_j > 0$, never $s_i - s_j$).
2. In `lax/special.py`, short-circuit `(a == 1 & x == 0)` to `b` and `(b == 1 & x == 1)` to `a` (or use `xlogy(a - 1, x)`) in `betainc` derivative rules.
3. In `numpy/linalg.py`, scale non-zero finite inputs by `m = lax.stop_gradient(jnp.max(jnp.abs(x)))` before squaring in 2-norm computation.
