using Test

# T-GUARDRAIL: the MCM contract holds in the files it covers. A `Particles` value passes
# through them as one ensemble, by branch-free arithmetic. Evaluating per particle, a new
# helper in src/mcm-helpers.jl, or a new reducer needs authorization (AGENTS.md, "Changes
# that require authorization"); the allowlists below are where that authorization is
# recorded, in review. The scan reads the parsed code, so comments and docstrings that
# mention these names do not count.

const _MCM_SRC = joinpath(dirname(@__DIR__), "src")

# The covered files: docs/src/developing.md, "What must lift".
function _mcm_covered_files()
    files = String[]
    for dir in ("material", "fiber-cross-section")
        for (root, _, names) in walkdir(joinpath(_MCM_SRC, dir)), name in names
            endswith(name, ".jl") && push!(files, joinpath(root, name))
        end
    end
    geometry = joinpath(_MCM_SRC, "geometry")
    for name in readdir(geometry)
        startswith(name, "path-geometry") && endswith(name, ".jl") &&
            push!(files, joinpath(geometry, name))
    end
    push!(files, joinpath(_MCM_SRC, "fiber", "fiber-path.jl"),
          joinpath(_MCM_SRC, "path-integral.jl"))
    return sort!(files)
end

# Names whose use in a covered file is a route around the contract: constructing an
# ensemble by hand, mapping over its samples, or reducing it outside `_mcm_p*`.
const _MCM_CONSTRUCTORS = (:Particles, :StaticParticles)
const _MCM_LANE_MAPS = (:bymap, :register_primitive)
const _MCM_REDUCERS = (:pmean, :pmaximum, :pminimum, :pextrema, :pquantile, :pstd,
                       :pvar, :pmedian, :pcov, :pcor, :nparticles)

# The name a definition binds, through `where`, return-type and qualified forms.
function _mcm_defined_name(sig)
    while sig isa Expr && sig.head in (:where, :(::))
        sig = sig.args[1]
    end
    sig isa Expr && sig.head === :call || return nothing
    f = sig.args[1]
    f isa Expr && f.head === :curly && (f = f.args[1])
    f isa Expr && f.head === :. && (f = f.args[end])
    f isa QuoteNode && (f = f.value)
    return f isa Symbol ? f : nothing
end

_mcm_is_definition(ex) = ex isa Expr && (ex.head === :function ||
    (ex.head === :(=) && _mcm_defined_name(ex.args[1]) !== nothing))

_mcm_callee(f) = f isa Symbol ? f :
    f isa Expr && f.head === :. && f.args[end] isa QuoteNode ? f.args[end].value : nothing

# Every contract-relevant use in `ex`, as `(enclosing function, token, line)`.
function _mcm_uses!(hits, ex, fname::Symbol, line::Int)
    if ex isa LineNumberNode
        return ex.line
    elseif ex isa QuoteNode
        ex.value === :particles && push!(hits, (fname, ".particles", line))
    elseif ex isa Symbol
        ex in _MCM_LANE_MAPS && push!(hits, (fname, string(ex), line))
    elseif ex isa Expr
        if _mcm_is_definition(ex)
            name = _mcm_defined_name(ex.args[1])
            name === nothing || (fname = name)
        end
        if ex.head === :call
            callee = _mcm_callee(ex.args[1])
            callee in _MCM_CONSTRUCTORS && push!(hits, (fname, "$(callee)(", line))
            callee in _MCM_REDUCERS && push!(hits, (fname, "$(callee)(", line))
        end
        for arg in ex.args
            line = something(_mcm_uses!(hits, arg, fname, line), line)
        end
    end
    return nothing
end

function _mcm_contract_hits()
    hits = Set{Tuple{String,Symbol,String}}()
    lines = Dict{Tuple{String,Symbol,String},Int}()
    for file in _mcm_covered_files()
        rel = relpath(file, dirname(_MCM_SRC))
        found = Tuple{Symbol,String,Int}[]
        _mcm_uses!(found, Meta.parseall(read(file, String); filename = file),
                   Symbol("<toplevel>"), 0)
        for (fname, token, line) in found
            key = (rel, fname, token)
            push!(hits, key)
            lines[key] = line
        end
    end
    return hits, lines
end

# Reviewed exceptions: `(file, enclosing function, token) => reason`.
const _MCM_CONTRACT_ALLOWLIST = Dict(
    ("src/fiber/fiber-path.jl", :common_mode_phase, "Particles(") =>
        "a solved fiber's retained samples are already scalar fibers; their phases are " *
        "packed back into one ensemble, the ensemble layer's per-sample decomposition",
)

# The definitions src/mcm-helpers.jl may hold. Adding one is a reviewed edit here.
const _MCM_HELPERS_PINNED = Set([
    :_mcm_is_particles, :_mcm_pmean, :_mcm_pmin, :_mcm_pmax, :_mcm_iszero_all,
    :_mcm_allfinite, :_mcm_nparticles, :_mcm_particle_sites!, :_mcm_particle_sites,
    # The particle-site walk's position key, type-level skip and unrolled field loop
    # (authorized, qq23).
    :_SiteKey, :_mcm_holds_no_particles, :_mcm_fields_sites!,
])

function _mcm_helper_definitions()
    file = joinpath(_MCM_SRC, "mcm-helpers.jl")
    names = Set{Symbol}()
    function visit(ex)
        ex isa Expr || return
        if _mcm_is_definition(ex)
            name = _mcm_defined_name(ex.args[1])
            name === nothing || push!(names, name)
        elseif ex.head in (:toplevel, :block, :macrocall)
            foreach(visit, ex.args)
        end
    end
    visit(Meta.parseall(read(file, String); filename = file))
    return names
end

@testset "MCM contract: covered files stay ensemble-level (T-GUARDRAIL)" begin
    files = _mcm_covered_files()
    # The scan would pass vacuously if the covered-file list went stale.
    @test length(files) >= 10
    @test all(isfile, files)

    hits, lines = _mcm_contract_hits()
    unexpected = sort!([key for key in hits if !haskey(_MCM_CONTRACT_ALLOWLIST, key)])
    for (file, fname, token) in unexpected
        @info "MCM contract: `$token` in $fname at $file:$(lines[(file, fname, token)])"
    end
    @test isempty(unexpected)

    # An exception whose use is gone is removed from the allowlist, not kept as a pass.
    stale = sort!([key for key in keys(_MCM_CONTRACT_ALLOWLIST) if !(key in hits)])
    @test isempty(stale)
end

@testset "MCM contract: the helper set is pinned (T-GUARDRAIL)" begin
    defined = _mcm_helper_definitions()
    @test setdiff(defined, _MCM_HELPERS_PINNED) == Set{Symbol}()
    @test setdiff(_MCM_HELPERS_PINNED, defined) == Set{Symbol}()
end
