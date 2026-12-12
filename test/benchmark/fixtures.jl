# Deterministic fibres for the performance harness.
#
# The route of the target workload: ~10 km with three 30 m spools (25 cm diameter) at the
# start, middle and end, a run of tight 90° conduit bends beside each spool, and long
# low-curvature transits between them. Spin period 12 m, core axis ratio 1.02.
# physical_cases.jl supplies bounded, seeded group draws.

using Bifrost
using Distributions: Normal
using MonteCarloMeasurements: Particles

const ROUTE_CROSS_SECTION = SMF28(ellipticity_axis_ratio = 1.02)
const ROUTE_SPIN_RATE = 2π / 12          # rad/m
const SPOOL_RADIUS_M = 0.125
const SPOOL_PITCH_M = 0.003
const SPOOL_TURNS = 30 / (2π * SPOOL_RADIUS_M)   # 30 m of fibre at the nominal radius
const TRANSIT_UNIT_M = 420.0             # 400 m straight + 20 m of R = 100 m bend

# Uncertainty widths. Thermal: σ = 2 K on every segment. Spool radius: σ = 0.6 %
# (0.75 mm on 125 mm), independent between spools.
const THERMAL_SIGMA_K = 2.0
const SPOOL_RADIUS_SIGMA_REL = 0.006

const LAMBDA_CENTRE_M = 1550e-9

"`n` wavelengths over 1500–1600 nm; one wavelength is the band centre."
wavelengths(n::Int) =
    n == 1 ? [LAMBDA_CENTRE_M] : collect(range(1500e-9, 1600e-9; length = n))

# axis_angle = -π/2 keeps the fiber the step baselines were recorded on, from when a
# helix curved 90° clockwise of its axis_angle.
spool!(pb; meta = AbstractMeta[]) =
    helix!(pb; radius = SPOOL_RADIUS_M, pitch = SPOOL_PITCH_M, turns = SPOOL_TURNS,
           axis_angle = -π / 2, meta)

function conduit!(pb; meta = AbstractMeta[])
    for (i, L) in enumerate((3.0, 5.0, 3.0, 5.0))
        straight!(pb; length = L, meta)
        bend!(pb; radius = 0.15, angle = π / 2, axis_angle = i * π / 2, meta)
    end
    return pb
end

function transit!(pb, L; meta = AbstractMeta[])
    for i in 1:round(Int, L / TRANSIT_UNIT_M)
        straight!(pb; length = 400.0, meta)
        bend!(pb; radius = 100.0, angle = 0.2, axis_angle = 0.7i, meta)
    end
    return pb
end

"""
    route_builder(kind; path, seg, spool) -> PathModel

`kind = :km1`: spool, conduit, 840 m transit, conduit (903.9 m).
`kind = :km10`: the full route, spool–conduit–transit–conduit three times over with
4 900 m transits (10 237.8 m).
"""
function route_builder(kind::Symbol; path, seg, spool)
    pb = path
    if kind === :km1
        spool!(pb; meta = spool(1)); conduit!(pb; meta = seg)
        transit!(pb, 840; meta = seg); conduit!(pb; meta = seg)
    elseif kind === :km10
        spool!(pb; meta = spool(1)); conduit!(pb; meta = seg)
        transit!(pb, 4900; meta = seg); conduit!(pb; meta = seg)
        spool!(pb; meta = spool(2)); conduit!(pb; meta = seg)
        transit!(pb, 4900; meta = seg); conduit!(pb; meta = seg)
        spool!(pb; meta = spool(3))
    else
        throw(ArgumentError("route_builder: unknown route :$kind"))
    end
    return pb
end

"""
    route_sample_builder(; path, seg, spool_extra, scale = 1.0) -> PathModel

A 6.2 m slice of the route's cost structure for quick ensemble timing: 1 m of
spool, a conduit straight and 90° bend, and spun transit with a gentle bend.
`scale` shrinks every length, for a warm-up that compiles the same methods.
"""
function route_sample_builder(; path, seg, spool_extra, scale = 1.0)
    pb = path
    helix!(pb; radius = SPOOL_RADIUS_M, pitch = SPOOL_PITCH_M,
           turns = scale * SPOOL_TURNS / 30, axis_angle = -π / 2,  # as `spool!`
           meta = vcat(seg, spool_extra))
    straight!(pb; length = scale * 2.0, meta = seg)
    bend!(pb; radius = 0.15, angle = scale * π / 2, axis_angle = π / 2, meta = seg)
    straight!(pb; length = scale * 2.5, meta = seg)
    bend!(pb; radius = 100.0, angle = scale * 0.005, axis_angle = 0.7, meta = seg)
    return pb
end

"""
    transit_builder(units; path) -> PathModel

`units` repeats of a 105 m spun-transit quarter unit (100 m straight, 5 m of
R = 100 m bend), for steps-per-metre linearity.
"""
function transit_builder(units::Int; path)
    pb = path
    for i in 1:units
        straight!(pb; length = 100.0)
        bend!(pb; radius = 100.0, angle = 0.05, axis_angle = 0.7i)
    end
    return pb
end
