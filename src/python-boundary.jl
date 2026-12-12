# The Julia half of the Python guest boundary (`src/bifrost_py`): the form Bifrost values
# take on reaching Python, and the ASCII spellings Python callers use for Bifrost's names.
# Pure Julia, so the Julia suite tests it; the Python → Julia conversion rules live in
# `src/python-rules.jl`.

"""
    to_python(x)

Return `x` in the form the Python guest receives it. A result record (see
`_python_record`) becomes a `NamedTuple` with ASCII field names; an array of ensemble
values becomes a plain array of samples, with the sample axis last; a tuple, a
`NamedTuple`, or a non-numeric array is converted entry by entry. Anything else, such as
a scalar `Particles`, a `Fiber`, or a `ParticleGroupSolution`, passes through unchanged,
so it can be handed back to Bifrost.
"""
to_python(x) = _python_record(x) ? _python_fields(x) : x

to_python(t::Tuple) = map(to_python, t)
to_python(nt::NamedTuple) =
    NamedTuple{map(python_name, keys(nt))}(map(to_python, values(nt)))

to_python(A::AbstractArray{<:Number}) = A
to_python(A::AbstractArray) = map(to_python, A)

to_python(z::Complex{<:_AbstractParticles}) =
    complex.(real(z).particles, imag(z).particles)

function to_python(A::AbstractArray{<:Union{_AbstractParticles,
                                              Complex{<:_AbstractParticles}}})
    S = map(x -> x isa Complex ? to_python(x) : x.particles, A)
    return [S[I][k] for I in CartesianIndices(A), k in eachindex(first(S))]
end

# The form in which Python presents an array `to_python` returned: `:numpy`, a numpy
# array; `:list`, a list of its presented entries; or `:julia`, the array itself. A
# polarization representation stays a Julia object, so it keeps its type and its products
# and can be handed back to Bifrost.
_python_array_form(A::AbstractArray) =
    eltype(A) <: Number ? :numpy : A isa AbstractVector ? :list : :julia
_python_array_form(::PolarizationMath._PolarizationArray) = :julia

# The result records Python receives field by field. A type is listed here deliberately:
# an unlisted type passes through as a Julia object, so a field added to a listed record
# reaches Python, and a new type does not leak its internal fields.
_python_record(x) = false
_python_record(::PathIntegral.PropagationSolution) = true
_python_record(::PathIntegral.PropagationRun) = true
_python_record(::PathIntegral.PropagatorStats) = true
_python_record(::PathGeometry.PathSample) = true
_python_record(::PathGeometry.Sample) = true
_python_record(::FiberCS.CrossSectionReport) = true
_python_record(::Nonlinear.NonlinearGainSpectrum) = true
_python_record(::Nonlinear.NonlinearIntensitySpectrum) = true

function _python_fields(r)
    fields = fieldnames(typeof(r))
    return NamedTuple{map(python_name, fields)}(map(f -> to_python(getfield(r, f)), fields))
end

# `ω` is spelled `w`, as in Bifrost's own ASCII names (`J_dw`, `n_phase_eff_dw`); every
# other Greek letter is spelled out (`λ_m` → `lambda_m`).
const _GREEK_ASCII = Dict(
    'α' => "alpha", 'β' => "beta", 'γ' => "gamma", 'δ' => "delta", 'ε' => "epsilon",
    'ζ' => "zeta", 'η' => "eta", 'θ' => "theta", 'κ' => "kappa", 'λ' => "lambda",
    'μ' => "mu", 'ν' => "nu", 'ξ' => "xi", 'π' => "pi", 'ρ' => "rho", 'σ' => "sigma",
    'τ' => "tau", 'φ' => "phi", 'χ' => "chi", 'ψ' => "psi", 'ω' => "w",
    'Γ' => "Gamma", 'Δ' => "Delta", 'Θ' => "Theta", 'Λ' => "Lambda", 'Σ' => "Sigma",
    'Φ' => "Phi", 'Ψ' => "Psi", 'Ω' => "Omega",
)

"""
    python_name(name::Symbol) -> Symbol

Return the ASCII spelling Python uses for `name`: Greek letters are transliterated
(`λ_m` → `lambda_m`, with `ω` spelled `w`, so `generator_Kω` → `generator_Kw`), and a
trailing `!` becomes `_b` (`straight!` → `straight_b`). Throws an `ArgumentError` for any
other non-ASCII character.
"""
function python_name(name::Symbol)
    s = String(name)
    endswith(s, "!") && (s = chop(s) * "_b")
    isascii(s) && return Symbol(s)
    return Symbol(join(isascii(c) ? string(c) : _greek_ascii(name, c) for c in s))
end

_greek_ascii(name, c) = get(_GREEK_ASCII, c) do
    throw(ArgumentError("python_name: no ASCII spelling for '$c' in :$name"))
end

"""
    python_names(mod::Module) -> Dict{String,String}

Map the Python spelling of every name `mod` exports to its Julia name. Throws an
`ArgumentError` naming both Julia names when two of them share a Python spelling.
"""
python_names(mod::Module) = _python_spellings(mod, names(mod))

"""
    python_guest_names(mods::Module...) -> Dict{String,Tuple{Module,String}}

Map the Python spelling of every name any of `mods` exports to the module and Julia name
it reaches. A spelling exported by several modules must name the same object in each,
and maps to the first; otherwise throws an `ArgumentError` naming both modules.
"""
function python_guest_names(mods::Module...)
    names_found = Dict{String,Tuple{Module,String}}()
    for mod in mods, (py, julia) in python_names(mod)
        found = get(names_found, py, nothing)
        if found === nothing
            names_found[py] = (mod, julia)
        elseif getproperty(found[1], Symbol(found[2])) !== getproperty(mod, Symbol(julia))
            throw(ArgumentError("$(found[1]).$(found[2]) and $mod.$julia share the " *
                                "Python spelling $py but are different objects"))
        end
    end
    return names_found
end

"""
    python_keywords(f) -> Dict{String,String}

Map the Python spelling of every keyword argument of `f`'s methods to its Julia name.
Throws an `ArgumentError` naming both Julia names when two keywords share a Python
spelling.
"""
function python_keywords(f)
    kws = Symbol[]
    for m in methods(f), k in Base.kwarg_decl(m)
        push!(kws, Symbol(replace(String(k), "..." => "")))
    end
    return _python_spellings(f, unique(kws))
end

function _python_spellings(owner, julia_names)
    spellings = Dict{String,String}()
    for n in julia_names
        py = String(python_name(n))
        other = get(spellings, py, nothing)
        other === nothing || throw(ArgumentError(
            "$owner: :$other and :$n share the Python spelling $py"))
        spellings[py] = String(n)
    end
    return spellings
end
