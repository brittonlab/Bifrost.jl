using Test
using Bifrost

# bibkey:wei2003a, the source of the fluorinated-silica elastic properties. Claims,
# categories and tolerances: human-review.jl beside closed_form.jl.
include(joinpath(@__DIR__, "reference-data", "papers",
                 "wei-2003-jncs-fluorine-silica-acoustic", "closed_form.jl"))

const _WEI_MP = Bifrost.MaterialProperties

@testset "Wei 2003: Tables 1-2 are the source of src's data" begin
    # T-GUARDRAIL: src's constants are the transcribed tables, exactly. Catches a typo in
    # either copy.
    samples = WEI_2003_TABLES_1_2.samples
    column(field) = Tuple(getfield(sample, field) for sample in samples)
    @test _WEI_MP._WEI_INDEX_633NM == column(:index)
    @test _WEI_MP._WEI_DENSITY == column(:density)
    @test _WEI_MP._WEI_VELOCITY_LONGITUDINAL == column(:velocity_longitudinal)
    @test _WEI_MP._WEI_VELOCITY_SHEAR == column(:velocity_shear)
    @test _WEI_MP._WEI_VELOCITY_LONGITUDINAL_DT == column(:velocity_longitudinal_dT)
    @test _WEI_MP._WEI_VELOCITY_SHEAR_DT == column(:velocity_shear_dT)
    @test _WEI_MP._WEI_TEMPERATURE_K == WEI_2003_TABLES_1_2.temperature_K
end

@testset "Wei 2003: transcription is self-consistent" begin
    # T-GUARDRAIL: c11 = ρV_l² and c44 = ρV_s² to the printed ±0.01 %. Catches a mistyped
    # density or velocity.
    for sample in WEI_2003_TABLES_1_2.samples
        @test sample.density * sample.velocity_longitudinal^2 ≈ sample.c11 rtol = 1e-4
        @test sample.density * sample.velocity_shear^2 ≈ sample.c44 rtol = 1e-4
    end
end

@testset "Wei 2003: src follows from the tables" begin
    # T-SIM-REGRESSION: closed_form.jl re-derives placement, lines and E, ν by its own
    # route. rtol 1e-12 is a reproducibility pin on the floating-point route.
    x_fs = _WEI_MP._WEI_FLUORINE_MOLAR_FRACTION
    # atol: src bisects 0–2 wt% 60 times, so the undoped specimen lands at ~1e-20, not 0.
    @test all(isapprox.(x_fs, WEI_2003_MOLAR_FRACTION; rtol = 1e-12, atol = 1e-18))
    # src's placements, now pinned to closed_form's: a last-ulp difference at the most doped
    # specimen would otherwise fall outside the elastic range.
    for x_f in x_fs, T_K in (293.15, 296.15, 299.15)
        glass = SilicaFluorinatedGlass(x_f)
        expected = wei_2003_expected(x_f, T_K)
        @test density(glass, T_K) ≈ expected.density rtol = 1e-12
        @test velocity_acoustic(glass, T_K) ≈ expected.velocity_acoustic rtol = 1e-12
        @test youngs_modulus(glass, T_K) ≈ expected.youngs_modulus rtol = 1e-12
        @test poisson_ratio(glass, T_K) ≈ expected.poisson_ratio rtol = 1e-12
    end
end
