# Polarization-resolved spontaneous scattering: the local source, its transport through one
# fiber realization to a receiver, and analyzer projections there.
#
# A pump of unit-trace coherency ρ_in, launched at the fiber start, has at arc length z the
# coherency ρ(z) = J_p(z)·ρ_in·J_p(z)† in the transported axes there, which are real.
# raman.jl and brillouin.jl each supply the local gain operator on the scattered field,
#
#     K = c_I·I + c_ρ·ρ + c_T·ρᵀ,
#
# and the same structure with each coefficient times its phonon factor N for the
# spontaneous source Q(z) = hν_s·P_p(z)·N·K(z), a coherency per unit length and per hertz.
# Light scattered at z reaches the receiver through the lossless transfer T(z) at its own
# frequency ν_s:
#
#     forward, receiver at s_end:     T(z) = B_end·J_s(s_end)·J_s(z)†
#     backward, receiver at s_start:  T(z) = B_start·J_s(z)ᵀ
#
# where J_s(z) maps the start's transported axes to those at z and B maps a port's
# transported axes into the lab basis (H along +y, V along +z). The backward transfer is
# the reciprocal transpose of the forward one in these shared real axes, so a rotator is
# taken to be reciprocal. With P_p(z) = P0·e^{−α_p(z − s_start)} and ℓ(z) the distance
# from z to the receiver, the receiver coherency is
#
#     C = hν_s·P0·(c_I·Π_I + c_ρ·Π_ρ + c_T·Π_T),
#     Π_S = ∫ e^{−α_p(z − s_start)}·e^{−α_s·ℓ(z)}·T(z)·S(z)·T(z)† dz,   S ∈ {I, ρ, ρᵀ}.
#
# Each loss acts once, outside the lossless Jones integration, and T is unitary, so
# Π_I = L_rx·I with L_rx the scalar collection length, and tr Π_ρ = tr Π_T = L_rx.

const _I2 = SMatrix{2,2,ComplexF64,4}(1, 0, 0, 1)
const _JonesSM = SMatrix{2,2,ComplexF64,4}
# The Jones matrices arriving at and leaving a list of positions.
const _JonesRecord = NamedTuple{(:arriving, :leaving),
                                Tuple{Vector{_JonesSM},Vector{_JonesSM}}}

# A unit-trace coherency in the lab basis from a deterministic polarization state.
_unit_coherency(state::Union{JonesVector{Float64},StokesVector{Float64},
                             CoherencyMatrix{Float64}}) = _unit_trace(coherency(state))
_unit_coherency(state) = throw(ArgumentError(
    "the pump polarization must be a deterministic JonesVector, StokesVector or " *
    "CoherencyMatrix; got $(typeof(state))"))

function _unit_trace(m::CoherencyMatrix)
    ρ = _JonesSM(m)
    t = real(tr(ρ))
    isfinite(t) && t > 0 ||
        throw(ArgumentError("the pump must carry finite, nonzero power"))
    return ρ / t
end

_nl_operator(c, ρ) = c.I * _I2 + c.rho * ρ + c.rhoT * transpose(ρ)

# Process interface, defined per kind in raman.jl and brillouin.jl: the gain coefficients
# of (I, ρ, ρᵀ) in W⁻¹m⁻¹, the same times the phonon factor, and the narrow spectral line
# a receiver channel must resolve, or `nothing`.
_nl_gain_coefficients(::Val{K}, args...; kwargs...) where {K} =
    throw(ArgumentError("unknown nonlinear kind :$(K); use :raman or :brillouin"))
_nl_source_coefficients(::Val{K}, args...; kwargs...) where {K} =
    throw(ArgumentError("unknown nonlinear kind :$(K); use :raman or :brillouin"))
_nl_spectral_line(::Val{K}, args...; kwargs...) where {K} =
    throw(ArgumentError("unknown nonlinear kind :$(K); use :raman or :brillouin"))

"""
    nl_gain_matrix(kind, cs, f, Δf, dir, pump; T_K=297.15, kwargs...) -> 2×2 Matrix

Return the local gain operator `K`, in W⁻¹m⁻¹, of process `kind` on the scattered field at
pump frequency `f` (Hz) and offset `Δf` (Hz, positive for Stokes), for a pump in the
polarization state `pump`: a [`JonesVector`](@ref), [`StokesVector`](@ref), or
[`CoherencyMatrix`](@ref), normalized to unit power. Pump and scattered field share one
set of real transverse axes, whichever way each travels. A scattered wave with unit Jones
vector `e` has the power gain coefficient `e'·K·e`, and `tr(K)/2` is the gain averaged
over scattered polarizations.

  - `:raman`: ``K_R = g_\\perp I + (g_\\parallel - 2g_\\perp)\\rho + g_\\perp\\rho^T``, with
    the copolarized gain ``g_\\parallel`` and cross-polarized gain ``g_\\perp`` of
    [`LinAgrawal`](@ref), the only supported `model` and the default (`model = :la`,
    `fR = nothing`; [bibkey:lin2006a](@cite), Eq. 1).
  - `:brillouin`: ``K_B = g_B \\rho``, with `g_B` the [`nl_gain`](@ref) of a Stokes wave
    aligned with the pump, for the single quasi-longitudinal acoustic mode of an ordinary
    single-mode fiber ([bibkey:zadok2008a](@cite), Eq. 3a). `dir` must be `:back`;
    `linewidth_Hz` is as for `nl_gain`.

Here ``\\rho`` is the unit-trace pump coherency and ``\\rho^T`` its transpose, which
differs from ``\\rho`` for elliptical light. Uncertain `T_K` lifts through `Particles`.
"""
function nl_gain_matrix(kind::_NLName, cs::FiberCrossSection, f, Δf, dir::_NLName, pump;
                        T_K = FIBER_T_REF_K_DEFAULT, kwargs...)
    kind, dir = Symbol(kind), Symbol(dir)
    kind in _NL_KINDS ||
        throw(ArgumentError("unknown nonlinear kind :$(kind); use :raman or :brillouin"))
    c = _nl_gain_coefficients(Val(kind), cs, f, Δf, dir; T_K, kwargs...)
    return Matrix(_nl_operator(c, _unit_coherency(pump)))
end

# ── Scattering geometry on one realization ─────────────────────────────────

# Pump launch, receiver, loss and accuracy controls for one scattering calculation. The
# pump's Jones matrices depend only on the node grid, so they are kept per grid.
struct _ScatterSetup{F<:Fiber}
    fiber::F
    f::Float64
    dir::Symbol
    ρ_in::_JonesSM
    B_start::SMatrix{2,2,Float64,4}
    B_end::SMatrix{2,2,Float64,4}
    α_pump::Float64
    α_signal::Union{Nothing,Float64}
    params::SolverParams
    rtol::Float64
    max_nodes::Int
    pump_jones::Dict{Vector{Float64},_JonesRecord}
end

function _scatter_setup(fiber::Fiber, f, dir::Symbol, pump; α_pump, α_signal,
                        require_labframe::Bool, params::SolverParams, rtol, max_nodes)
    _check_nl_direction(dir)
    getfield(fiber, :_samples) === nothing || throw(ArgumentError(
        "polarization-resolved scattering transports light through one fiber " *
        "realization; select a sample with scalarize(fiber, i)"))
    _nonlinear_cross_section(fiber)
    f isa Real && isfinite(f) && f > 0 || throw(ArgumentError(
        "the pump frequency must be a positive finite real in Hz"))
    0 < rtol < 1 || throw(ArgumentError("rtol must lie in (0, 1); got $rtol"))
    max_nodes > 2 || throw(ArgumentError("max_nodes must exceed 2; got $max_nodes"))
    start, finish = _validated_endpoints(fiber; require_labframe)
    B_start, B_end = _endpoint_lab_basis(start), _endpoint_lab_basis(finish)
    # The launch state, from the lab basis into the start's transported axes.
    ρ_in = _JonesSM(transpose(B_start) * _unit_coherency(pump) * B_start)
    αp = isnothing(α_pump) ? smf28_attenuation(u.c / f) : _nl_attenuation(α_pump)
    αs = isnothing(α_signal) ? nothing : _nl_attenuation(α_signal)
    return _ScatterSetup(fiber, Float64(f), dir, ρ_in, SMatrix{2,2,Float64,4}(B_start),
                         SMatrix{2,2,Float64,4}(B_end), αp, αs, params, Float64(rtol),
                         Int(max_nodes), Dict{Vector{Float64},_JonesRecord}())
end

function _nl_attenuation(α)
    α isa Real && isfinite(α) && α >= 0 || throw(ArgumentError(
        "a power attenuation coefficient must be a finite, nonnegative real in 1/m; " *
        "got $α"))
    return Float64(α)
end

_signal_attenuation(setup::_ScatterSetup, ν_s) =
    _scattered_attenuation(nothing, setup.α_signal, ν_s)

_collection_length(setup::_ScatterSetup, αs) = _receiver_length(
    setup.dir, setup.fiber.s_end - setup.fiber.s_start, setup.α_pump, αs)

# The pump's Jones matrices on a node grid, computed once per grid.
function _pump_jones(setup::_ScatterSetup, nodes::Vector{Float64})
    return get!(setup.pump_jones, nodes) do
        _fiber_jones_positions(setup.fiber, u.c / setup.f, nodes; params = setup.params)
    end
end

# The number of Simpson panels on each breakpoint interval before any refinement: enough
# that the transfer products the integrand carries turn by at most π/8 between nodes.
# Forward, those are J_s†·J_p (the ρ term) and J_s†·conj(J_p) (the ρᵀ term), turning at
# rates bounded by the norms of K_p − K_s and conj(K_p) − K_s; backward, J_sᵀ·J_p and
# J_sᵀ·conj(J_p), with K_p + K_sᵀ and conj(K_p) + K_sᵀ. For linear birefringence one of
# each pair turns at the round-trip rate. The rates are sampled at five points. A count
# rounds up to a power of two, so nearby scattered frequencies share node grids and with
# them the pump's Jones matrices.
function _initial_panels(setup::_ScatterSetup, intervals, λs)
    Kp = generator_K(setup.fiber, u.c / setup.f)
    Ks = generator_K(setup.fiber, λs)
    rate(u) = begin
        A, B = Kp(u), Ks(u)
        setup.dir === :forward ? max(norm(A - B), norm(conj(A) - B)) :
                                 max(norm(A + transpose(B)), norm(conj(A) + transpose(B)))
    end
    return map(intervals) do (a, b)
        r = maximum(k -> rate(a + (k - 0.5) * (b - a) / 5), 1:5)
        iszero(r) ? 1 : nextpow(2, max(1, ceil(Int, (b - a) * r / (2 * (π / 8)))))
    end
end

# The node grids, `panels[i]` Simpson panels on breakpoint interval i, and at every node
# the pump's coherency in local axes and the scattered light's lossless transfer to the
# receiver. A rotator turns the light where it sits, so both jump there: `arriving` holds
# the state reaching a node and `leaving` the state leaving it. `nothing` when the grids
# would exceed `max_nodes`.
function _node_transport(setup::_ScatterSetup, intervals, panels, λs)
    fiber = setup.fiber
    grids = [collect(range(a, b; length = 2n + 1))
             for ((a, b), n) in zip(intervals, panels)]
    nodes = sort!(unique!(reduce(vcat, grids)))
    length(nodes) <= setup.max_nodes || return nothing
    Jp = _pump_jones(setup, nodes)
    Js = λs == u.c / setup.f ? Jp :
        _fiber_jones_positions(fiber, λs, nodes; params = setup.params)
    Js_end = Js.leaving[end]
    function state(k, side)
        P, S = getfield(Jp, side)[k], getfield(Js, side)[k]
        T = setup.dir === :forward ? setup.B_end * Js_end * S' :
                                     setup.B_start * transpose(S)
        return (ρ = P * setup.ρ_in * P', T = T)
    end
    leaving = map(k -> state(k, :leaving), eachindex(nodes))
    arriving = map(eachindex(nodes)) do k
        Jp.arriving[k] == Jp.leaving[k] && Js.arriving[k] == Js.leaving[k] ? leaving[k] :
            state(k, :arriving)
    end
    index = Dict(nodes[k] => k for k in eachindex(nodes))
    return (; grids, nodes, index, arriving, leaving, Js_end)
end

# The node state a grid uses at its j-th node: arriving at its right end, leaving
# elsewhere.
_grid_state(nt, g, j) = (j == lastindex(g) ? nt.arriving : nt.leaving)[nt.index[g[j]]]

# Simpson quadrature of Π_ρ and Π_T on the node grids.
function _kernel_quadrature(setup::_ScatterSetup, nt, αs)
    s0, s1 = setup.fiber.s_start, setup.fiber.s_end
    Πρ, ΠT = zero(_JonesSM), zero(_JonesSM)
    for g in nt.grids
        h = (last(g) - first(g)) / (length(g) - 1)
        for j in eachindex(g)
            weight = j == firstindex(g) || j == lastindex(g) ? 1 : (iseven(j) ? 4 : 2)
            z = g[j]
            ℓ = setup.dir === :forward ? s1 - z : z - s0
            w = (h * weight / 3) * exp(-setup.α_pump * (z - s0) - αs * ℓ)
            x = _grid_state(nt, g, j)
            Πρ += w * x.T * x.ρ * x.T'
            ΠT += w * x.T * transpose(x.ρ) * x.T'
        end
    end
    return (rho = Πρ, rhoT = ΠT)
end

# Halve the node spacing on every breakpoint interval until `compute(nodes)` changes by at
# most `rtol`, as `distance` measures it. Returns the value, the last change, and the node
# count. `BudgetNotMetError` names `quantity` when that needs more than `max_nodes`
# nodes, and when two halvings in a row fail to shrink the change fourfold: the errors of
# Simpson's rule and of a fourth-order Magnus step fall sixteenfold per halving, so the
# change has reached the error of the Jones matrices themselves.
function _refine_nodes(compute, distance, setup::_ScatterSetup, λs, quantity::Symbol)
    fiber = setup.fiber
    b = fiber_breakpoints(fiber)
    intervals = [(b[i], b[i + 1]) for i in firstindex(b):lastindex(b) - 1]
    panels = _initial_panels(setup, intervals, λs)
    previous = nothing
    estimates = Float64[]
    level = 0
    while true
        nt = _node_transport(setup, intervals, panels, λs)
        nt === nothing && throw(BudgetNotMetError(
            quantity, setup.rtol, isempty(estimates) ? nothing : last(estimates),
            :run_limit, :fiber, fiber.sample_index, level, level))
        current = compute(nt)
        if previous !== nothing
            estimate = distance(current, previous)
            estimate <= setup.rtol && return current, estimate, length(nt.nodes)
            push!(estimates, estimate)
            length(estimates) >= 3 && estimate > estimates[end - 2] / 4 &&
                throw(BudgetNotMetError(quantity, setup.rtol, estimate, :stagnation,
                                        :fiber, fiber.sample_index, level, level))
        end
        previous = current
        panels = 2 .* panels
        level += 1
    end
end

# The transport kernels Π_I, Π_ρ and Π_T (m, 2×2 in the receiver's lab basis) for light
# scattered at frequency `ν_s`, refined until successive Simpson estimates differ by at
# most `rtol·L_rx` in Frobenius norm.
function _scatter_kernels(setup::_ScatterSetup, ν_s)
    αs = _signal_attenuation(setup, ν_s)
    L_rx = _collection_length(setup, αs)
    distance(x, y) = max(norm(x.rho - y.rho), norm(x.rhoT - y.rhoT)) / L_rx
    Π, estimate, nodes = _refine_nodes(nt -> _kernel_quadrature(setup, nt, αs), distance,
                                       setup, u.c / ν_s, :coherency)
    return (I = L_rx * _I2, rho = Π.rho, rhoT = Π.rhoT, L_rx, error = estimate, nodes)
end

# ── Receiver coherency ──────────────────────────────────────────────────────

# hν_s·P0·Σ s_k·Π_k at one offset, with `s` the kind's source coefficients.
_coherency_density(s, Π, hνP) = hνP * (s.I * Π.I + s.rho * Π.rho + s.rhoT * Π.rhoT)

# ∫ₐᵇ g(x) dx of a possibly Particles-valued tuple `g`, by Simpson's rule on a uniform
# grid doubled until no component changes by more than `rtol` of the largest one. A narrow `line` (centre, half width) is resolved through x = c + h·tan(θ), which
# makes a Lorentzian of that width uniform in θ.
function _channel_integral(g, a, b, line, rtol)
    if line === nothing
        θa, θb = float(a), float(b)
        point = θ -> (θ, one(θ))
    else
        c, h = line.center, line.hwhm
        θa, θb = atan((a - c) / h), atan((b - c) / h)
        point = θ -> (c + h * tan(θ), h * (1 + tan(θ)^2))
    end
    simpson = n -> begin
        θs = range(θa, θb; length = 2n + 1)
        step = (θb - θa) / (2n)
        acc = nothing
        for j in eachindex(θs)
            weight = j == firstindex(θs) || j == lastindex(θs) ? 1 : (iseven(j) ? 4 : 2)
            x, jac = point(θs[j])
            term = map(v -> (step * weight * jac / 3) * v, g(x))
            acc = acc === nothing ? term : map(+, acc, term)
        end
        acc
    end
    n = 16
    previous = simpson(n)
    for _ in 1:14
        n *= 2
        current = simpson(n)
        change = maximum(_mcm_pmax.(abs.(map(-, current, previous))))
        size = maximum(_mcm_pmax.(abs.(current)))
        change <= rtol * size && return current
        previous = current
    end
    throw(BudgetNotMetError(:channel, rtol, nothing, :run_limit, :channel, nothing, 15, 15))
end

# The channel coherency ∫ T(Δf)·C(Δf) dΔf over [lo, hi]. The kernels vary on the scale of
# the fiber's polarization-mode dispersion, slowly but not negligibly across a wide
# channel. They are interpolated quadratically across panels of a uniform frequency grid,
# and the scalar source weights, which can hold a narrow line, are integrated against
# each interpolation basis function. The panels halve until the channel coherency changes
# by at most `rtol` of its trace; kernels already computed are reused.
function _channel_coherency(setup::_ScatterSetup, source, line, lo, hi, transmission, P0)
    f = setup.f
    kernels = Dict{Float64,Any}()
    kernel(Δf) = get!(() -> _scatter_kernels(setup, f - Δf), kernels, Δf)
    previous = nothing
    estimate = nothing
    for level in 0:7
        m = 2^level
        grid = range(lo, hi; length = 2m + 1)
        C = zero(_JonesSM) * zero(P0)
        for p in 1:m
            x0, x1, x2 = grid[2p - 1], grid[2p], grid[2p + 1]
            basis(x) = ((x - x1) * (x - x2) / ((x0 - x1) * (x0 - x2)),
                        (x - x0) * (x - x2) / ((x1 - x0) * (x1 - x2)),
                        (x - x0) * (x - x1) / ((x2 - x0) * (x2 - x1)))
            weights = x -> begin
                s = source(x)
                t = (transmission === nothing ? 1.0 : transmission(x)) *
                    u.ħ * 2π * (f - x) * P0
                ℓ = basis(x)
                (t * s.I * ℓ[1], t * s.I * ℓ[2], t * s.I * ℓ[3],
                 t * s.rho * ℓ[1], t * s.rho * ℓ[2], t * s.rho * ℓ[3],
                 t * s.rhoT * ℓ[1], t * s.rhoT * ℓ[2], t * s.rhoT * ℓ[3])
            end
            w = _channel_integral(weights, x0, x2, line, setup.rtol)
            Π = (kernel(x0), kernel(x1), kernel(x2))
            for i in 1:3
                C += w[i] * Π[i].I + w[3 + i] * Π[i].rho + w[6 + i] * Π[i].rhoT
            end
        end
        if previous !== nothing
            trace = real(C[1, 1] + C[2, 2])
            estimate = _mcm_pmax(sqrt(sum(abs2, C - previous)) / trace)
            estimate <= setup.rtol &&
                return C, maximum(p -> p.error, values(kernels)),
                       maximum(p -> p.nodes, values(kernels))
        end
        previous = C
    end
    throw(BudgetNotMetError(:channel, setup.rtol, estimate, :run_limit, :channel, nothing,
                            8, 8))
end

"""
    NonlinearCoherency

Result of [`nl_coherency`](@ref): the polarization of light scattered by a pump in one
fiber realization, at a receiver.

# Fields
- `kind::Symbol`: `:raman` or `:brillouin`.
- `direction::Symbol`: travel direction of the scattered light, `:forward` or `:back`.
- `port::Symbol`: the receiver, `:end` of the fiber for forward light and `:start` for
  backward light.
- `f_Hz::Float64`: pump frequency (Hz).
- `offset_Hz`: the offset `Δf` (Hz, positive for Stokes), or `nothing` for a channel.
- `channel_Hz`: the channel bounds `(lo, hi)` in offset (Hz), or `nothing`.
- `coherency::CoherencyMatrix`: the receiver coherency ``C``, in the lab basis of the
  receiver port, in W/Hz for an offset and in W for a channel.
- `power`: its trace, in the same unit.
- `analyzers::NamedTuple`: the power behind each requested ideal analyzer, in the same unit.
- `pump::JonesVector`: the launched pump state, normalized.
- `intensity::Float64`: pump intensity (W/m²).
- `fiber::Fiber`: the fiber, with `path` replaced by `nothing`.
- `params::NamedTuple`: the process keywords, such as `model` or `linewidth_Hz`.
- `error_estimate::Float64`: the last relative change of the arc-length quadrature.
- `nodes::Int`: the number of arc-length nodes it used.
"""
struct NonlinearCoherency{C<:CoherencyMatrix,P,A<:NamedTuple,O,H,F<:Fiber,K<:NamedTuple}
    kind::Symbol
    direction::Symbol
    port::Symbol
    f_Hz::Float64
    offset_Hz::O
    channel_Hz::H
    coherency::C
    power::P
    analyzers::A
    pump::JonesVector{Float64}
    intensity::Float64
    fiber::F
    params::K
    error_estimate::Float64
    nodes::Int
end

"""
    nl_coherency(kind, fiber, f, Δf, dir, I; pump = Canonical.H(), T_K = fiber.T_ref_K,
                 α_pump = nothing, α_signal = nothing, channel = nothing,
                 transmission = nothing, analyzers = (H = Canonical.H(), V = Canonical.V()),
                 require_labframe = true, rtol = 1e-6,
                 params = SolverParams(rtol = 1e-10, atol = 1e-13), max_nodes = 2^19,
                 kwargs...) -> NonlinearCoherency

Return the coherency of spontaneous scattering of process `kind` at a receiver, for a
continuous-wave pump of frequency `f` (Hz) and intensity `I` (W/m²) launched at the start
of the single fiber realization `fiber` in the polarization state `pump`, a
[`JonesVector`](@ref) in the lab basis (H along +y, V along +z). `dir` is the travel
direction of the scattered light: `:forward` light is received at the end of the fiber and
`:back` light at its start. `Δf` (Hz) is the offset `ν_p − ν_s`, positive for Stokes.

Each element of fiber contributes the local source
``Q(z) = h\\nu_s P_p(z) N K(z)``, with `K` the [`nl_gain_matrix`](@ref) for the pump's
local polarization, `N = n_th + 1` for Stokes and `n_th` for anti-Stokes light, and
``P_p(z) = I A_\\mathrm{eff} e^{-\\alpha_p z}``. The source travels to the receiver
through the fiber's own Jones matrices at the scattered frequency, the reciprocal
transpose for backward light. Pump and scattered light
attenuate once each, at `α_pump` and `α_signal` (1/m), which default to
[`smf28_attenuation`](@ref) at their own wavelengths. The receiver coherency is in the
lab basis of the receiver port, in W/Hz; with `channel = (lo, hi)` (Hz of offset) it is
integrated over the channel, weighted by `transmission(Δf)` if given, and is in W.

`analyzers` names ideal analyzers by their Jones vectors; their powers fill the result's
`analyzers` field, and [`analyzer_power`](@ref) gives others. Jones vectors at the `:start`
port are in the same lab axes as the pump's, so a state named for its handedness there,
such as `Canonical.R()`, has the opposite handedness relative to backward light's own
direction.

`kwargs` are the process keywords of [`nl_gain_matrix`](@ref). For `:raman` the source at
`Δf = 0` is the finite limit of both sides; for `:brillouin` the phonon factor is the
occupancy of the acoustic mode at the Brillouin shift, `n_th(ν_B) + 1`, at every offset,
and only the Stokes line is modeled.

The arc-length quadrature refines until successive estimates agree within `rtol` of the
collection length, and `params` sets the Jones integration tolerances.
A [`BudgetNotMetError`](@ref) reports a calculation that needs more than `max_nodes`
nodes, or one whose quadrature stops improving because `rtol` asks for more than the
accuracy `params` gives the Jones matrices. `require_labframe` is the option of `solve`
for a [`PropagationProblem`](@ref). Uncertain `T_K` lifts through `Particles`; a fiber
that retains samples must first be reduced to one realization with
`scalarize(fiber, i)`.
"""
function nl_coherency(kind::_NLName, fiber::Fiber, f, Δf, dir::_NLName, I;
                      pump::JonesVector = Canonical.H(), T_K = fiber.T_ref_K,
                      α_pump = nothing, α_signal = nothing, channel = nothing,
                      transmission = nothing,
                      analyzers::NamedTuple = (H = Canonical.H(), V = Canonical.V()),
                      require_labframe::Bool = true, rtol::Real = 1e-6,
                      params::SolverParams = SolverParams(rtol = 1e-10, atol = 1e-13),
                      max_nodes::Integer = 2^19, kwargs...)
    kind, dir = Symbol(kind), Symbol(dir)
    kind in _NL_KINDS ||
        throw(ArgumentError("unknown nonlinear kind :$(kind); use :raman or :brillouin"))
    I isa Real && isfinite(I) && I > 0 || throw(ArgumentError(
        "the pump intensity must be a positive finite real in W/m²"))
    setup = _scatter_setup(fiber, f, dir, pump; α_pump, α_signal, require_labframe,
                           params, rtol, max_nodes)
    cs = _nonlinear_cross_section(fiber)
    kindv = Val(kind)
    P0 = I * mode_area_eff(cs, u.c / f, T_K)
    source(δf) = _nl_source_coefficients(kindv, cs, f, δf, dir; T_K, kwargs...)
    if channel === nothing
        Δf isa Real && isfinite(Δf) ||
            throw(ArgumentError("Δf must be a finite real in Hz"))
        f - Δf > 0 ||
            throw(ArgumentError("the scattered frequency f − Δf must be positive"))
        s = source(Δf)
        Π = _scatter_kernels(setup, f - Δf)
        C = _coherency_density(s, Π, u.ħ * 2π * (f - Δf) * P0)
        estimate, nodes, offset, bounds = Π.error, Π.nodes, Float64(Δf), nothing
    else
        lo, hi = channel
        lo < hi && isfinite(lo) && isfinite(hi) || throw(ArgumentError(
            "channel must be finite offsets (lo, hi) with lo < hi, in Hz"))
        f - hi > 0 ||
            throw(ArgumentError("the scattered frequency f − hi must be positive"))
        source(lo); source(hi)   # validate the process and its offset range at both edges
        line = _nl_spectral_line(kindv, cs, f, dir; T_K, kwargs...)
        C, estimate, nodes = _channel_coherency(setup, source, line, lo, hi, transmission,
                                                P0)
        offset, bounds = nothing, (Float64(lo), Float64(hi))
    end
    ρ = CoherencyMatrix(C)
    power = real(C[1, 1] + C[2, 2])
    projections = map(e -> analyzer_power(ρ, e), analyzers)
    return NonlinearCoherency(kind, dir, dir === :forward ? :end : :start, Float64(f),
                              offset, bounds, ρ, power, projections,
                              JonesVector(pump / norm(pump)), Float64(I),
                              _fiber_without_path(fiber), (; kwargs...), estimate, nodes)
end

"""
    analyzer_power(C, e::JonesVector; extinction_ratio = 0, efficiency = 1)

Return the power behind an analyzer that passes the polarization state `e` of the
coherency `C`, a [`CoherencyMatrix`](@ref) or a [`NonlinearCoherency`](@ref). An ideal
analyzer gives ``e^† C e`` for normalized `e`. A real one also passes the fraction
`extinction_ratio` of the orthogonal state, and a detector behind it records the
fraction `efficiency`. The result is in the unit of `C`.
"""
function analyzer_power(C::CoherencyMatrix, e::JonesVector; extinction_ratio::Real = 0,
                        efficiency::Real = 1)
    0 <= extinction_ratio <= 1 ||
        throw(ArgumentError("extinction_ratio must lie in [0, 1]"))
    0 <= efficiency <= 1 || throw(ArgumentError("efficiency must lie in [0, 1]"))
    a, b = e
    n = sqrt(abs2(a) + abs2(b))
    n > 0 || throw(ArgumentError("an analyzer state must be nonzero"))
    a, b = a / n, b / n
    project(x, y) = real(conj(x) * (C[1, 1] * x + C[1, 2] * y) +
                         conj(y) * (C[2, 1] * x + C[2, 2] * y))
    passed = project(a, b)
    blocked = project(-conj(b), conj(a))
    return efficiency * (passed + extinction_ratio * blocked)
end

analyzer_power(r::NonlinearCoherency, e::JonesVector; kwargs...) =
    analyzer_power(r.coherency, e; kwargs...)

function Base.show(io::IO, r::NonlinearCoherency)
    print(io, "NonlinearCoherency(:", r.kind, ", :", r.direction, ", power = ", r.power,
          r.channel_Hz === nothing ? " W/Hz)" : " W)")
end

# ── Seeded Stokes gain ──────────────────────────────────────────────────────
#
# A weak wave seeded at the end of the fiber away from its receiver grows along its own
# direction of travel. In the receiver's frame, Ẽ(z) = T(z)·E(z), the lossless transport
# drops out, and with ζ the distance travelled the field obeys
#
#     dẼ/dζ = ½·P_p(z)·H(z)·Ẽ,    H(z) = T(z)·K(z)·T(z)†,
#
# with K the local gain operator at the wave's offset. H is Hermitian but not
# anti-Hermitian, so this is a gain equation, integrated here rather than by the lossless
# propagator. The panel propagators, each a fourth-order Magnus step through the panel's
# ends and midpoint, multiply in the order the wave meets them, the last on the left.

# The ordered product of the panel propagators on the node grids.
function _gain_magnus(setup::_ScatterSetup, nt, c, P0)
    s0 = setup.fiber.s_start
    rate(x, z) = (P0 * exp(-setup.α_pump * (z - s0)) / 2) *
                 (x.T * _nl_operator(c, x.ρ) * x.T')
    forward = setup.dir === :forward
    G = _I2
    for g in (forward ? nt.grids : reverse(nt.grids))
        n = (length(g) - 1) ÷ 2
        for p in (forward ? (1:n) : (n:-1:1))
            A0 = rate(_grid_state(nt, g, 2p - 1), g[2p - 1])
            A1 = rate(_grid_state(nt, g, 2p), g[2p])
            A2 = rate(_grid_state(nt, g, 2p + 1), g[2p + 1])
            τ = g[2p + 1] - g[2p - 1]
            # The wave enters a panel at its left end going forward, at its right end
            # going backward; the commutator is [A(exit), A(entry)].
            entry, exit = forward ? (A0, A2) : (A2, A0)
            Ω = (τ / 6) * (A0 + 4A1 + A2) + (τ^2 / 12) * (exit * entry - entry * exit)
            G = exp(Ω) * G
        end
    end
    return G
end

"""
    NonlinearGainTransfer

Result of [`nl_gain_transfer`](@ref): the small-signal transfer of a weak wave amplified by
a pump in one fiber realization.

# Fields
- `kind::Symbol`: `:raman` or `:brillouin`.
- `direction::Symbol`: travel direction of the wave, `:forward` or `:back`.
- `input_port::Symbol`, `port::Symbol`: where the wave enters and where it is received,
  `:start` and `:end` of the fiber for forward travel, `:end` and `:start` backward.
- `f_Hz::Float64`, `offset_Hz::Float64`: pump frequency and the wave's offset (Hz).
- `transfer::JonesMatrix`: the field transfer from the lab basis of the input port to that
  of the receiver, with gain and the wave's loss; a seed `e` arrives as `transfer * e`.
- `gain::JonesMatrix`: the gain alone, in the receiver's lab basis, so that
  `transfer = sqrt(loss) * gain * lossless`.
- `lossless::JonesMatrix`: the unitary transfer of the wave with neither pump nor loss.
- `loss::Float64`: the wave's power transmission without the pump.
- `gain_max`, `gain_min::Float64`: the principal on-off power gains, the squared singular
  values of `gain`.
- `seed_max`, `seed_min::JonesVector`: the seed states at the input port that see them.
- `output_max`, `output_min::JonesVector`: the states those seeds arrive in.
- `pump::JonesVector`, `intensity::Float64`, `fiber::Fiber`, `params::NamedTuple`,
  `error_estimate::Float64`, `nodes::Int`: as for [`NonlinearCoherency`](@ref), with the
  error estimate relative to the norm of `gain`.
"""
struct NonlinearGainTransfer{F<:Fiber,K<:NamedTuple}
    kind::Symbol
    direction::Symbol
    input_port::Symbol
    port::Symbol
    f_Hz::Float64
    offset_Hz::Float64
    transfer::JonesMatrix{Float64}
    gain::JonesMatrix{Float64}
    lossless::JonesMatrix{Float64}
    loss::Float64
    gain_max::Float64
    gain_min::Float64
    seed_max::JonesVector{Float64}
    seed_min::JonesVector{Float64}
    output_max::JonesVector{Float64}
    output_min::JonesVector{Float64}
    pump::JonesVector{Float64}
    intensity::Float64
    fiber::F
    params::K
    error_estimate::Float64
    nodes::Int
end

"""
    nl_gain_transfer(kind, fiber, f, Δf, dir, I; pump = Canonical.H(),
                     T_K = fiber.T_ref_K, α_pump = nothing, α_signal = nothing,
                     require_labframe = true, rtol = 1e-6,
                     params = SolverParams(rtol = 1e-10, atol = 1e-13), max_nodes = 2^19,
                     kwargs...) -> NonlinearGainTransfer

Return the small-signal transfer of a weak wave at offset `Δf` (Hz, positive for Stokes)
that travels in direction `dir` through the single fiber realization `fiber`, amplified by
a continuous-wave pump of frequency `f` (Hz) and intensity `I` (W/m²) launched at the start
of the fiber in the polarization state `pump`. A `:forward` wave enters at the start of the
fiber and is received at its end; a `:back` wave enters at the end and is received at the
start.

Along its direction of travel the wave's field grows at ``\\tfrac12 P_p(z) K(z)``, with
`K` the [`nl_gain_matrix`](@ref) for the pump's local polarization, while the fiber's
birefringence turns it. The local gains are applied in the order the wave meets them,
so the result holds the polarization pulling that a strong gain produces. The pump is
undepleted, and `α_pump`, `α_signal`, `require_labframe`, `rtol`, `params`, `max_nodes`,
and the process keywords are as for [`nl_coherency`](@ref), with `rtol` relative to the
norm of the gain. The result holds the principal gains and the seed states that see them,
so neither needs a seed to be chosen.

The transfer keeps the gain part of the response alone. On the Brillouin resonance that
is the whole coupling. At a detuning ``\\delta`` from it, the omitted refractive part is
``2\\delta/\\Delta\\nu_B`` times the gain part, with ``\\Delta\\nu_B`` the gain's full
width at half maximum, so the transfer holds only well inside the linewidth. The
Raman-induced index and the pump's Kerr cross-phase modulation, which turns the wave's
polarization by an angle of order ``\\gamma P_0 \\mathcal{L}_p``, are also omitted.
`:brillouin` needs `Δf > 0`, since only the Stokes line is modeled, and the temperature
must be deterministic.
"""
function nl_gain_transfer(kind::_NLName, fiber::Fiber, f, Δf, dir::_NLName, I;
                          pump::JonesVector = Canonical.H(), T_K = fiber.T_ref_K,
                          α_pump = nothing, α_signal = nothing,
                          require_labframe::Bool = true, rtol::Real = 1e-6,
                          params::SolverParams = SolverParams(rtol = 1e-10, atol = 1e-13),
                          max_nodes::Integer = 2^19, kwargs...)
    kind, dir = Symbol(kind), Symbol(dir)
    kind in _NL_KINDS ||
        throw(ArgumentError("unknown nonlinear kind :$(kind); use :raman or :brillouin"))
    _mcm_is_particles(T_K) && throw(ArgumentError(
        "the seeded gain needs a deterministic temperature; evaluate each sample of T_K"))
    I isa Real && isfinite(I) && I > 0 || throw(ArgumentError(
        "the pump intensity must be a positive finite real in W/m²"))
    Δf isa Real && isfinite(Δf) || throw(ArgumentError("Δf must be a finite real in Hz"))
    f - Δf > 0 ||
        throw(ArgumentError("the scattered frequency f − Δf must be positive"))
    kind === :brillouin && Δf <= 0 && throw(UnsupportedPropertyError(
        "brillouin", "an anti-Stokes offset (only the Stokes line is modeled)"))
    setup = _scatter_setup(fiber, f, dir, pump; α_pump, α_signal, require_labframe,
                           params, rtol, max_nodes)
    cs = _nonlinear_cross_section(fiber)
    P0 = I * mode_area_eff(cs, u.c / f, T_K)
    c = _nl_gain_coefficients(Val(kind), cs, f, Δf, dir; T_K, kwargs...)
    ν_s = f - Δf
    (G, Js_end), estimate, nodes = _refine_nodes(
        nt -> (_gain_magnus(setup, nt, c, P0), nt.Js_end),
        (x, y) -> norm(x[1] - y[1]) / norm(x[1]), setup, u.c / ν_s, :gain_transfer)
    lossless = setup.dir === :forward ?
        setup.B_end * Js_end * transpose(setup.B_start) :
        setup.B_start * transpose(Js_end) * transpose(setup.B_end)
    loss = exp(-_signal_attenuation(setup, ν_s) * (fiber.s_end - fiber.s_start))
    F = svd(G)
    seed(k) = JonesVector(lossless' * F.V[:, k])
    output(k) = JonesVector(F.U[:, k])
    forward = dir === :forward
    return NonlinearGainTransfer(
        kind, dir, forward ? :start : :end, forward ? :end : :start, Float64(f),
        Float64(Δf), JonesMatrix(sqrt(loss) * G * lossless), JonesMatrix(G),
        JonesMatrix(lossless), loss, F.S[1]^2, F.S[2]^2, seed(1), seed(2), output(1),
        output(2), JonesVector(pump / norm(pump)), Float64(I),
        _fiber_without_path(fiber), (; kwargs...), estimate, nodes)
end

function Base.show(io::IO, r::NonlinearGainTransfer)
    print(io, "NonlinearGainTransfer(:", r.kind, ", :", r.direction, ", gains = ",
          r.gain_max, ", ", r.gain_min, ")")
end
