# Numerical drift capture 07. capture_07.toml holds the answers this file recorded by
# running its problem versions on Bifrost at CAPTURE_REVISION. The file is frozen: the
# drift test checks its SHA-256 against the recorded one. A new checkpoint is a new
# capture_NN.jl, never an edit here.
#
#   julia --threads=8 test/drift/capture_07.jl OUTPUT.toml [CHECKOUT]
#
# Without CHECKOUT, a detached worktree at CAPTURE_REVISION is created in a temporary
# directory, its environment is resolved, and the worktree is removed afterwards. Same
# host and package versions (recorded under [packages]) reproduce the answers bit for
# bit. PythonCall needs JULIA_CONDAPKG_BACKEND=Null and JULIA_PYTHONCALL_EXE, as for the
# test suite.
#
# At CAPTURE_REVISION the LP₀₁ core parameter is the exact eigenvalue (#468), the
# common-mode bend shift is the exact second-order shift of the step-index LP₀₁ mode
# (#469), the asymmetric thermal-stress birefringence is weighted by (n_core/n_eff)·q_B
# (#489), and germania's linear thermo-optic coefficient is 1.6554e-7 and its softening
# end member 100 °C.

const CAPTURE_REVISION = "9bbcbe9fd3f1b1236d521ba8c1377d24e9fe4bf1"
const CAPTURE_PROBLEMS = (:straight, :bend, :helix, :constant_spin, :sinusoidal_spin,
                          :rotators, :thermal_strain)
const CAPTURE_VALUES = [-1.0, 0.2, 1.3]
const CAPTURE_WAVELENGTHS = [1500e-9, 1550e-9, 1600e-9]
const CAPTURE_OUTPUT_POINT = (12.0, 0.0, 0.0)

if get(ENV, "BIFROST_DRIFT_CAPTURE", "") != "payload"
    output = abspath(ARGS[1])
    repo = dirname(dirname(@__DIR__))
    created = length(ARGS) < 2
    checkout = created ? mktempdir() : abspath(ARGS[2])
    julia = Base.julia_cmd()
    if created
        run(`git -C $repo worktree add --detach $checkout $CAPTURE_REVISION`)
        run(`$julia --project=$checkout -e 'using Pkg; Pkg.instantiate()'`)
    end
    try
        payload = `$julia --project=$checkout --threads=$(Threads.nthreads()) $(@__FILE__)`
        run(addenv(`$payload $output`, "BIFROST_DRIFT_CAPTURE" => "payload"))
    finally
        created && run(`git -C $repo worktree remove --force $checkout`)
    end
    exit()
end

# Payload: runs inside the checkout's environment, using only its API.
using Bifrost, LinearAlgebra, TOML, Pkg, SHA
using Bifrost.PolarizationMath.Canonical: rotator

function capture_problem(name, value)
    spin = name == :constant_spin ? 2.7 + value / 10 :
        name == :sinusoidal_spin ?
            (offset = 1.7, amplitude = 0.4 + value / 50, wavenumber = 2.3, phase = 0.31) :
            0.0
    meta = name == :thermal_strain ?
        [MetaAdd(:T_K, value), MetaAdd(:tension, 0.2 + value / 20)] : AbstractMeta[]
    path = PathModel()
    straight!(path; length = 0.31 + value / 100, twist = 0.7, meta)
    if name in (:bend, :constant_spin, :sinusoidal_spin, :thermal_strain)
        bend!(path; radius = 0.071 + value / 1000, angle = 2π, axis_angle = 0.43, meta)
        bend!(path; radius = 0.093, angle = 2π, axis_angle = 1.17, meta)
    elseif name == :helix
        helix!(path; radius = 0.081, pitch = 0.0, turns = 2.0, axis_angle = -π / 2, meta)
    elseif name == :rotators
        rotator!(path, rotator((1.0, 0.2, -0.3, 0.4)))
    end
    straight!(path; length = 0.23, twist = -0.4, meta)
    labframe!(path; point = CAPTURE_OUTPUT_POINT)
    xs = SMF28(ellipticity_axis_ratio = 1.02 + value / 1000, ellipticity_axis_angle = 0.37)
    return solve(FiberModel(path; cross_section = xs, T_ref_K = 250.0, spin))
end

# The fixed-control solve returns J in the fiber's endpoint frames; record it in lab axes.
function capture_lab_basis(f, s)
    frame = bishop_frame(f.path, s)
    return [frame.bishop_e1[2] frame.bishop_e2[2];
            frame.bishop_e1[3] frame.bishop_e2[3]]
end
capture_lab(f, J) = capture_lab_basis(f, f.s_end) * J * capture_lab_basis(f, f.s_start)'

BLAS.set_num_threads(1)
root = dirname(dirname(pathof(Bifrost)))
revision = readchomp(`git -C $root rev-parse HEAD`)
revision == CAPTURE_REVISION || error("capture requires $CAPTURE_REVISION; loaded $revision")
params = Bifrost.PathIntegral.SolverParams(rtol = 1e-11, atol = 1e-14)
rows = Dict{String,Any}[]
for name in CAPTURE_PROBLEMS, value in CAPTURE_VALUES, wavelength in CAPTURE_WAVELENGTHS
    f = capture_problem(name, value)
    fixed = Bifrost.PathIntegral._fixed_budget_run(f, wavelength, true, params)
    Jlab, Glab = capture_lab(f, fixed.J), capture_lab(f, fixed.J_dw)
    push!(rows, Dict("problem" => string(name), "value" => value, "lambda_m" => wavelength,
        "length_m" => f.s_end - f.s_start, "J_real" => vec(real.(Jlab)),
        "J_imag" => vec(imag.(Jlab)), "J_dw_real" => vec(real.(Glab)),
        "J_dw_imag" => vec(imag.(Glab)), "dgd_s" => fixed.dgd,
        "phase_rad" => common_mode_phase(f; λ_m = wavelength),
        "accepted" => sum(s.accepted_steps for s in fixed.stats),
        "rejected" => sum(s.rejected_steps for s in fixed.stats)))
end
versions = Dict(p.name => string(p.version) for p in values(Pkg.dependencies())
                if p.version !== nothing)
metadata = Dict("revision" => revision, "julia" => string(VERSION),
    "threads" => Threads.nthreads(), "blas_threads" => BLAS.get_num_threads(),
    "host" => gethostname(), "rtol" => params.rtol, "atol" => params.atol,
    "capture_sha256" => bytes2hex(sha256(read(@__FILE__))),
    "manifest_sha256" => bytes2hex(sha256(read(joinpath(root, "Manifest.toml")))))
open(ARGS[1], "w") do io
    TOML.print(io, Dict("metadata" => metadata, "packages" => versions, "case" => rows);
               sorted = true)
end
println("Captured ", length(rows), " cases from ", revision)
