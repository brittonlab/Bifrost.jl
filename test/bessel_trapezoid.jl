# Bessel functions for test references, sharing no code with Bifrost: the integral
# representations
#
#     J_n(x) = (1/2π)∫₀^{2π} cos(nθ − x sin θ) dθ,
#     K_n(x) = ∫₀^∞ exp(−x cosh t) cosh(nt) dt
#
# by trapezoid rules. Both converge exponentially (a periodic integrand; one decaying
# double-exponentially), to below 1e-14 at these node counts for J_n with |x| ≤ 6 and K_n
# with x ≥ 0.1. Included by test/test_fiber_cross_section.jl,
# test/test_acoustic_mode.jl and test/spun_fiber_fixture.jl.
const _BESSEL_θ = range(0, 2π; length = 129)[1:end-1]
const _BESSEL_t = range(0, 9; length = 361)
_bessel_J(n, x) = sum(cos(n * θ - x * sin(θ)) for θ in _BESSEL_θ) / length(_BESSEL_θ)
_bessel_K(n, x) = step(_BESSEL_t) *
    (sum(exp(-x * cosh(t)) * cosh(n * t) for t in _BESSEL_t) - exp(-x) / 2)

# Core parameter u of the scalar LP₀₁ mode at normalized frequency V, the root of
# u·J₁(u)/J₀(u) = w·K₁(w)/K₀(w), w = √(V² − u²), by bisection below J₀'s first zero.
function _lp01_U_bisection(V)
    f(u) = (w = sqrt(V^2 - u^2);
            u * _bessel_J(1, u) / _bessel_J(0, u) - w * _bessel_K(1, w) / _bessel_K(0, w))
    lo, hi = 1e-6, min(V, 2.4048) - 1e-9
    for _ in 1:60
        mid = (lo + hi) / 2
        f(mid) < 0 ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end
