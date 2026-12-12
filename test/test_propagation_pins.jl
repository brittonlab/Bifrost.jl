using Test
using Bifrost
using Bifrost: TEST_PIN_REPRODUCIBILITY, TEST_PIN_REPRODUCIBILITY_DGD,
               TEST_PIN_REPRODUCIBILITY_JONES
isdefined(@__MODULE__, :_fixture_lane_run) || include("fixed_lane_fixture.jl")
using Bifrost.PathIntegral: _fixed_budget_run
# Pins exercise retained fixed-control numerics in transported coordinates.
using Bifrost.PathIntegral: SolverParams
using MonteCarloMeasurements: Particles

# T-SIM-REGRESSION throughout. Propagation and geometry pinned on the topologies that
# restructuring the path containers moves at the ulp level — spinning, joined,
# connector and strained paths — and that no other golden covers. Geometry literals
# captured first; J, DGD and Φ recaptured with the fourth-order, material-frame
# solve and the plane-strain thermal-stress factor; J, DGD and Φ again with
# the q_B birefringence weight and the corrected germania thermo-optic and softening
# constants. They pin *unchanged*, never *correct*.
#
# Tolerances are the TEST_PIN_REPRODUCIBILITY constants (src/utils/constants.jl). They pin
# the deterministic step sequence of the rtol = 1e-10 solve, not its accuracy (its
# truncation error on J is up to 6.7e-11 against rtol = 1e-13). A physical move — a lost
# or migrated spin turn, a Bishop-frame discontinuity, an unscaled connector or lead-out,
# a dropped strain factor — moves J by ≥ 1.9e-5 in the detector proofs recorded with the
# commit that added this file.
#
# `:T_K` excursions keep every segment inside the material layer's guarded
# [200, 325] K window.

# The MCM suite's elliptical cross section: a constant linear birefringence even on a
# straight segment makes J a sensitive proxy for the accumulated axis phases.
const _PIN_XS = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036),
    SilicaGermaniaGlass(0.0),
    8.2e-6,
    125e-6;
    ellipticity_axis_ratio = 1.03,
    ellipticity_axis_angle = 0.4,
)
const _PIN_TREF   = 297.15
const _PIN_LAMBDA = 1550e-9
# Explicit solver tolerances; the pins hold this solve's deterministic step sequence.
const _PIN_PARAMS = SolverParams(rtol = 1e-10, atol = 1e-13)
# Geometry sample points, as fractions of the built path's arc length.
const _PIN_S_FRACTIONS = (0.1, 0.35, 0.6, 0.85)

_pin_fiber(spec) = Fiber(spec; cross_section = _PIN_XS, T_ref_K = _PIN_TREF)

# P1 — a real cubic connector in the integrand.
function _pin_P1_jumpto_cubic()
    sb = PathBuilder()
    straight!(sb; length = 0.3, twist = 2.0)
    bend!(sb; radius = 0.06, angle = π / 3, axis_angle = 0.4)
    jumpto!(sb; point = (0.25, 0.15, 0.6), incoming_tangent = (0.0, 1.0, 1.0) ./ sqrt(2.0),
            min_bend_radius = 0.1)
    return _pin_fiber(sb)
end

# P2 — a strained straight lead-out with its twist divided by the strain factor.
function _pin_P2_seal_extra_tension()
    sb = PathBuilder()
    straight!(sb; length = 0.3)
    bend!(sb; radius = 0.08, angle = π / 2, axis_angle = 0.2,
          meta = [MetaAdd(:tension, 2.0)])
    straight!(sb; length = 0.2, twist = 3.0, meta = [MetaAdd(:tension, 2.0)])
    return _pin_fiber(sb)
end

# P3 — an interior connector, followed by a bend placed in its exit frame.
function _pin_P3_jumpby_interior()
    sb = PathBuilder()
    straight!(sb; length = 0.25)
    # Absolute target of the former relative jump (Δ = (0.08, 0.05, 0.3)).
    jumpto!(sb; point = (0.08, 0.05, 0.55), incoming_tangent = (0.0, 0.0, 1.0))
    bend!(sb; radius = 0.09, angle = π / 4, axis_angle = π / 6)
    return _pin_fiber(sb)
end

# P4 — an oblique bend, after which the transported Bishop frame lies 5π/6 from the lab
# anchor of the local tangent. The segments after the bend are frame-independent:
# straights, then a connector to a global target and tangent, whose curvature carries
# the transported frame into the bend term.
function _pin_P4_inherit_join()
    sb = PathBuilder()
    straight!(sb; length = 0.2)
    bend!(sb; radius = 0.05, angle = π / 2, axis_angle = π / 6)
    straight!(sb; length = 0.25, twist = 6.0)
    straight!(sb; length = 0.15)
    jumpto!(sb; point = (0.55, 0.40, 0.35), incoming_tangent = (0.0, 0.6, 0.8),
            min_bend_radius = 0.1)
    return _pin_fiber(sb)
end

# P5 — spin entry phases accumulated over bend, helix and twisted straight.
function _pin_P5_spin_run()
    sb = PathBuilder()
    spin!(sb; rate = 5.0)
    bend!(sb; radius = 0.1, angle = π / 2, axis_angle = π / 4)
    # axis_angle = -π/2 is the orientation these pins were captured with: before a fix, a
    # helix curved 90° clockwise of its axis_angle. Same fiber, so the pins stand.
    helix!(sb; radius = 0.04, pitch = 0.03, turns = 1.0, axis_angle = -π / 2)
    straight!(sb; length = 0.2, twist = 1.5)
    return _pin_fiber(sb)
end

# P6 — one constant-rate spin run over strain of opposite sign before and after a bend,
# so the material columns differ from physical arc length along the whole run.
function _pin_P6_spin_inherit_strained()
    sb = PathBuilder()
    spin!(sb; rate = 3.0)
    straight!(sb; length = 0.4, meta = [MetaAdd(:T_K, 24.0)])
    bend!(sb; radius = 0.08, angle = π / 3, axis_angle = 0.3)
    straight!(sb; length = 0.5, meta = [MetaAdd(:T_K, -40.0)])
    straight!(sb; length = 0.3)
    return _pin_fiber(sb)
end

# P7 — a connector with its own :T_K under upstream :T_K: target-length re-solve.
# `ΔT` is scalar here and `Particles` in the MCM pin below.
function _pin_P7_builder(ΔT)
    sb = PathBuilder()
    straight!(sb; length = 0.3, meta = [MetaAdd(:T_K, ΔT)])
    bend!(sb; radius = 0.1, angle = π / 2, meta = [MetaAdd(:T_K, ΔT)])
    jumpto!(sb; point = (0.5, 0.0, 0.5), incoming_tangent = (1.0, 0.0, 0.0),
            meta = [MetaAdd(:T_K, ΔT)], min_bend_radius = 0.1)
    return sb
end
_pin_P7_jumpto_own_TK_upstream_TK() = _pin_fiber(_pin_P7_builder(-40.0))

# P9 — the named sinusoid opened twice: its argument is run-local, so the second spin!
# restarts it at 0 while the phase carries over.
function _pin_P9_spin_sinusoid_inherit()
    rate = (offset = 2.0, amplitude = 1.5, wavenumber = 4.0, phase = 0.3)
    sb = PathBuilder()
    spin!(sb; rate)
    straight!(sb; length = 0.3)
    bend!(sb; radius = 0.1, angle = π / 3)
    spin!(sb; rate)
    straight!(sb; length = 0.4)
    return _pin_fiber(sb)
end

const _PIN_TOPOLOGIES = (
    P1_jumpto_cubic                = _pin_P1_jumpto_cubic,
    P2_seal_extra_tension          = _pin_P2_seal_extra_tension,
    P3_jumpby_interior             = _pin_P3_jumpby_interior,
    P4_inherit_join                = _pin_P4_inherit_join,
    P5_spin_run                    = _pin_P5_spin_run,
    P6_spin_inherit_strained       = _pin_P6_spin_inherit_strained,
    P7_jumpto_own_TK_upstream_TK   = _pin_P7_jumpto_own_TK_upstream_TK,
    P9_spin_sinusoid_inherit       = _pin_P9_spin_sinusoid_inherit,
)

# Particle values of the three :T_K sites in the MCM pin (T ∈ [257, 322] K); the
# first is the scalar P7 excursion.
const _PIN_MCM_TK = [-40.0, -15.0, 5.0, 24.0]
_pin_P7_model() = FiberModel(_pin_P7_builder(Particles(_PIN_MCM_TK));
                             cross_section = _PIN_XS, T_ref_K = _PIN_TREF)

# Every pinned observable of one scalar fiber; the geometry is queried on the fiber's
# own (strained) built path.
function _pin_observables(fiber)
    # Fixed-control regression in transported coordinates, before public lab conversion.
    run = _fixed_budget_run(fiber, _PIN_LAMBDA, true, _PIN_PARAMS)
    J, G = run.J, run.J_dw
    path = fiber.path
    L = Float64(arc_length(path))
    s = map(frac -> frac * L, _PIN_S_FRACTIONS)
    return (J = J, dgd = dgd(J, G),
            Φ = common_mode_phase(fiber; λ_m = _PIN_LAMBDA),
            position = map(si -> position(path, si), s),
            bishop_e1 = map(si -> bishop_e1(path, si), s),
            spin_phase = map(si -> spin_phase(path, si), s),
            twist_phase = map(si -> twist_phase(path, si), s))
end

const _PIN_REF = (
    P1_jumpto_cubic = (
        J = ComplexF64[  # column-major: [1,1], [2,1], [1,2], [2,2]
            0.009137824640742781 - 0.27235817065995216im,
            -0.30590559074444956 + 0.9122276561181903im,
            0.30590559074444956 + 0.9122276561181903im,
            0.009137824640742781 + 0.27235817065995216im,
        ],
        dgd = 5.2932921423755024e-15,
        Φ = 4.283508421344504e6,
        position = (
            [0.0, 0.0, 0.07305337715556791], [0.0, 0.0, 0.2556868200444876],
            [0.07953177388920926, 0.03663920706623678, 0.40057572471809455],
            [0.20165953976177528, 0.09674675955760807, 0.5223413413671842],
        ),
        bishop_e1 = (
            [1.0, 0.0, 0.0], [1.0, 0.0, 0.0],
            [0.7283994466633548, -0.11000374533006024, -0.6762643137959289],
            [0.7283994466633548, -0.11000374533006024, -0.6762643137959289],
        ),
        spin_phase = (
            0.0, 0.0, 0.0, 0.0,
        ),
        twist_phase = (
            0.14610675431113582, 0.5113736400889752, 0.6, 0.6,
        ),
    ),
    P2_seal_extra_tension = (
        J = ComplexF64[  # column-major: [1,1], [2,1], [1,2], [2,2]
            0.38257314263299114 + 0.4180320786573015im,
            -0.19155068861772132 + 0.8013708913102904im,
            0.19155068861772132 + 0.8013708913102904im,
            0.38257314263299114 - 0.4180320786573015im,
        ],
        dgd = 4.2648039625866815e-15,
        Φ = 3.671902315551835e6,
        position = (
            [0.0, 0.0, 0.06263809777554406], [0.0, 0.0, 0.2192333422144042],
            [0.03260082667746142, 0.006608514733400281, 0.36501890615348553],
            [0.18293878738413338, 0.03708352808655116, 0.38017619933651003],
        ),
        bishop_e1 = (
            [1.0, 0.0, 0.0], [1.0, 0.0, 0.0],
            [0.6014904560083648, -0.08078188381308925, -0.7947852027928413],
            [0.03946950299855752, -0.19470917115432523, -0.9800665778412416],
        ),
        spin_phase = (
            0.0, 0.0, 0.0, 0.0,
        ),
        twist_phase = (
            0.0, 0.0, 0.0, 0.31874801517403256,
        ),
    ),
    P3_jumpby_interior = (
        J = ComplexF64[  # column-major: [1,1], [2,1], [1,2], [2,2]
            0.09863026177844997 + 0.6944791941734103im,
            0.002656387423647908 + 0.7127156964229284im,
            -0.002656387423647908 + 0.7127156964229284im,
            0.09863026177844997 - 0.6944791941734103im,
        ],
        dgd = 4.878033075461585e-15,
        Φ = 3.7495937524175816e6,
        position = (
            [0.0, 0.0, 0.06394769652513783], [0.0, 0.0, 0.2238169378379824],
            [0.029499540590967238, 0.018437212869354524, 0.37746907209975605],
            [0.07892083652459439, 0.049325522827871504, 0.5248071244530533],
        ),
        bishop_e1 = (
            [1.0, 0.0, 0.0], [1.0, 0.0, 0.0],
            [0.9110973374585647, -0.055564164088397115, -0.40842902118369623],
            [0.9963394848124475, -0.0022878219922203976, -0.08545406294728806],
        ),
        spin_phase = (
            0.0, 0.0, 0.0, 0.0,
        ),
        twist_phase = (
            0.0, 0.0, 0.0, 0.0,
        ),
    ),
    P4_inherit_join = (
        J = ComplexF64[  # column-major: [1,1], [2,1], [1,2], [2,2]
            0.8307764730404895 - 0.2934250514327763im,
            -0.44152177211329785 - 0.1696193260923117im,
            0.44152177211329785 - 0.1696193260923117im,
            0.8307764730404895 + 0.2934250514327763im,
        ],
        dgd = 3.3168741420316705e-15,
        Φ = 5.549083604951734e6,
        position = (
            [0.0, 0.0, 0.0946372109111364],
            [0.08893251404677593, 0.05134521092461625, 0.25],
            [0.293828086027651, 0.16964172456353677, 0.25],
            [0.48034699726735186, 0.30515601869216574, 0.28198802094925646],
        ),
        bishop_e1 = (
            [1.0, 0.0, 0.0], [0.25, -0.4330127018922193, -0.8660254037844387],
            [0.25, -0.43301270189221935, -0.8660254037844387],
            [0.5502449943947466, -0.2094543458071618, -0.8083064537451249],
        ),
        spin_phase = (
            0.0, 0.0, 0.0, 0.0,
        ),
        twist_phase = (
            0.0, 0.31614253109539503, 1.5, 1.5,
        ),
    ),
    P5_spin_run = (
        J = ComplexF64[  # column-major: [1,1], [2,1], [1,2], [2,2]
            0.9336122405629976 - 0.0726354247626026im,
            -0.25292148350423366 + 0.24315222088747643im,
            0.25292148350423366 + 0.24315222088747643im,
            0.9336122405629976 + 0.0726354247626026im,
        ],
        dgd = 2.010861573494634e-15,
        Φ = 3.5778776668296037e6,
        position = (
            [0.01276055733035609, 0.012760557330356087, 0.057302417062835925],
            [0.12249760108114019, 0.07541963386610963, 0.0980258416627386],
            [0.063139948421613, 0.03252542292359806, 0.07118625595175279],
            [0.14992577431744192, 0.1499257743174418, 0.07021146725070694],
        ),
        bishop_e1 = (
            [0.909769233799855, -0.09023076620014497, -0.4051892768351101],
            [-0.4748137399952785, -0.572123817380745, -0.6687497662783745],
            [0.9548191030560026, 0.29011110240248256, -0.06446726845576148],
            [0.706521640328337, -0.706521640328338, -0.04067362161783702],
        ),
        spin_phase = (
            0.30509560262288155, 1.0678346091800854, 1.8305736157372894, 2.593312622294493,
        ),
        twist_phase = (
            0.0, 0.0, 0.0, 0.16270697881970328,
        ),
    ),
    P6_spin_inherit_strained = (
        J = ComplexF64[  # column-major: [1,1], [2,1], [1,2], [2,2]
            0.38259630252088617 + 0.031497064759545945im,
            -0.7151591217523878 + 0.5841022468568615im,
            0.7151591217523878 + 0.5841022468568615im,
            0.38259630252088617 - 0.031497064759545945im,
        ],
        dgd = 6.312610939295603e-15,
        Φ = 7.527105445827717e6,
        position = (
            [0.0, 0.0, 0.1283770188095728],
            [0.014066550808254941, 0.004351294071968798, 0.44625524261751176],
            [0.27523237731382316, 0.08513935136939882, 0.6125277786836096],
            [0.5407628035100653, 0.1672775375661892, 0.7729990521955756],
        ),
        bishop_e1 = (
            [1.0, 0.0, 0.0],
            [0.8320213842091846, -0.05196187502334667, -0.5523046077688385],
            [0.5436660962725806, -0.14116061834875876, -0.8273456687450107],
            [0.5436660962725807, -0.1411606183487588, -0.8273456687450109],
        ),
        spin_phase = (
            0.3851260651949135, 1.3479431455005142, 2.310789350950185, 3.273630827644106,
        ),
        twist_phase = (
            0.0, 0.0, 0.0, 0.0,
        ),
    ),
    P7_jumpto_own_TK_upstream_TK = (
        J = ComplexF64[  # column-major: [1,1], [2,1], [1,2], [2,2]
            -0.4782758614040817 + 0.5976769166247312im,
            -0.012374156264168722 + 0.6433361360819766im,
            0.012374156264168722 + 0.6433361360819766im,
            -0.4782758614040817 - 0.5976769166247312im,
        ],
        dgd = 6.929161664089483e-15,
        Φ = 5.154906329017373e6,
        position = (
            [0.0, 0.0, 0.08793484721852557],
            [0.00030237507751809087, 0.0, 0.30776412348723176],
            [0.16873119895411015, 1.8216750252272556e-18, 0.41486646543036226],
            [0.3730851924186894, 1.5992394903998126e-17, 0.46622480985330095],
        ),
        bishop_e1 = (
            [1.0, 0.0, 0.0], [0.9969761839103916, 0.0, -0.0777077133589261],
            [0.25851784947152473, 4.163005412695717e-18, -0.9660064810883093],
            [0.49324171124691935, 5.948047043810928e-17, -0.8698923003948312],
        ),
        spin_phase = (
            0.0, 0.0, 0.0, 0.0,
        ),
        twist_phase = (
            0.0, 0.0, 0.0, 0.0,
        ),
    ),
    P9_spin_sinusoid_inherit = (
        J = ComplexF64[  # column-major: [1,1], [2,1], [1,2], [2,2]
            0.8203536273065692 + 0.019202640164895188im,
            -0.5715221365670746 + 0.0036921794999194863im,
            0.5715221365670746 + 0.0036921794999194863im,
            0.8203536273065692 - 0.019202640164895188im,
        ],
        dgd = 3.654134854850256e-15,
        Φ = 4.718500097690277e6,
        position = (
            [0.0, 0.0, 0.08047197551196598],
            [0.0, 0.0, 0.2816519142918809],
            [0.11764706116944826, 0.0, 0.42565858935451195],
            [0.29187399888465276, 0.0, 0.5262485587444694],
        ),
        bishop_e1 = (
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.5000000000000001, 0.0, -0.8660254037844386],
            [0.5000000000000001, 0.0, -0.8660254037844386],
        ),
        spin_phase = (
            0.21440260840496816, 0.8676714247383505, 1.5032360059460101, 2.1550527753188238,
        ),
        twist_phase = (
            0.0, 0.0, 0.0, 0.0,
        ),
    ),
)

const _PIN_MCM_REF = (  # one entry per particle of _PIN_MCM_TK
    (
        J = ComplexF64[  # column-major: [1,1], [2,1], [1,2], [2,2]
            -0.47827586140408135 + 0.5976769166247315im,
            -0.012374156264169014 + 0.6433361360819754im,
            0.012374156264169014 + 0.6433361360819754im,
            -0.47827586140408135 - 0.5976769166247315im,
        ],
        dgd = 6.929161664089489e-15,
        Φ = 5.154906329017373e6,
    ),
    (
        J = ComplexF64[  # column-major: [1,1], [2,1], [1,2], [2,2]
            -0.4461296165543162 + 0.6090927282593497im,
            -0.012341790862372332 + 0.655608186200406im,
            0.012341790862372332 + 0.655608186200406im,
            -0.4461296165543162 - 0.6090927282593497im,
        ],
        dgd = 6.776841540608725e-15,
        Φ = 5.155702397065123e6,
    ),
    (
        J = ComplexF64[  # column-major: [1,1], [2,1], [1,2], [2,2]
            -0.4198973272565526 + 0.6176648842813777im,
            -0.012310528409157941 + 0.6648494387293775im,
            0.012310528409157941 + 0.6648494387293775im,
            -0.4198973272565526 - 0.6176648842813777im,
        ],
        dgd = 6.654987370828999e-15,
        Φ = 5.156369215505319e6,
    ),
    (
        J = ComplexF64[  # column-major: [1,1], [2,1], [1,2], [2,2]
            -0.39455339981250326 + 0.625339879520108im,
            -0.012276386645539903 + 0.6731470419671305im,
            0.012276386645539903 + 0.6731470419671305im,
            -0.39455339981250326 - 0.625339879520108im,
        ],
        dgd = 6.5393505513843e-15,
        Φ = 5.157035756937746e6,
    ),
)

@testset "scalar pins: $name" for (name, make_fiber) in pairs(_PIN_TOPOLOGIES)
    # T-SIM-REGRESSION
    ref = _PIN_REF[name]
    o = _pin_observables(make_fiber())
    @testset "J, DGD, Φ" begin
        for k in eachindex(o.J)
            @test real(o.J[k]) ≈ real(ref.J[k]) atol = TEST_PIN_REPRODUCIBILITY_JONES
            @test imag(o.J[k]) ≈ imag(ref.J[k]) atol = TEST_PIN_REPRODUCIBILITY_JONES
        end
        @test o.dgd ≈ ref.dgd rtol = TEST_PIN_REPRODUCIBILITY_DGD
        @test o.Φ ≈ ref.Φ rtol = TEST_PIN_REPRODUCIBILITY
    end
    @testset "geometry at s = $(frac)·L" for (i, frac) in pairs(_PIN_S_FRACTIONS)
        for k in eachindex(ref.position[i])
            @test o.position[i][k] ≈ ref.position[i][k] atol = TEST_PIN_REPRODUCIBILITY
            @test o.bishop_e1[i][k] ≈ ref.bishop_e1[i][k] atol = TEST_PIN_REPRODUCIBILITY
        end
        @test o.spin_phase[i] ≈ ref.spin_phase[i] rtol = TEST_PIN_REPRODUCIBILITY atol =
              TEST_PIN_REPRODUCIBILITY
        @test o.twist_phase[i] ≈ ref.twist_phase[i] rtol = TEST_PIN_REPRODUCIBILITY atol =
              TEST_PIN_REPRODUCIBILITY
    end
end

@testset "MCM pin: P7 per particle" begin
    # T-SIM-REGRESSION: an absolute per-lane pin, not the ensemble-vs-oracle consistency
    # of test_mcm_correctness.jl, so it catches a connector that is consistent between
    # the two sides but wrong on every lane.
    physical = _fixture_realizations(_pin_P7_model())
    res = _fixture_lane_run(physical, _PIN_LAMBDA, true, _PIN_PARAMS;
                            physical_path = physical.physical_path)
    Jm = res.J
    Φm = Particles([common_mode_phase(f; λ_m = _PIN_LAMBDA) for f in physical.samples])
    @testset "ΔT = $(ΔT) K" for (i, ΔT) in pairs(_PIN_MCM_TK)
        ref = _PIN_MCM_REF[i]
        for k in eachindex(Jm)
            @test real(Jm[k]).particles[i] ≈
                  real(ref.J[k]) atol = TEST_PIN_REPRODUCIBILITY_JONES
            @test imag(Jm[k]).particles[i] ≈
                  imag(ref.J[k]) atol = TEST_PIN_REPRODUCIBILITY_JONES
        end
        @test res.dgd.particles[i] ≈ ref.dgd rtol = TEST_PIN_REPRODUCIBILITY_DGD
        @test Φm.particles[i] ≈ ref.Φ rtol = TEST_PIN_REPRODUCIBILITY
    end
end
