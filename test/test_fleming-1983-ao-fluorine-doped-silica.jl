using Test
using Bifrost

# bibkey:fleming1983a, the source of the fluorinated-silica index step. Claims,
# categories and tolerances: human-review.jl beside closed_form.jl.
include(joinpath(@__DIR__, "reference-data", "papers",
                 "fleming-1983-ao-fluorine-doped-silica", "closed_form.jl"))

const _FW_MP = Bifrost.MaterialProperties

@testset "Fleming & Wood 1983: Table II is the source of src's Sellmeier fits" begin
    # T-GUARDRAIL: src's constants are the transcribed Table II, exactly. Catches a typo in
    # either copy.
    @test _FW_MP._FLEMING_WOOD_SELLMEIER_F1WT == FLEMING_WOOD_1983_TABLE_II.w1
    @test _FW_MP._FLEMING_WOOD_SELLMEIER_F2WT == FLEMING_WOOD_1983_TABLE_II.w2
    @test _FW_MP._FLEMING_WOOD_SELLMEIER_SILICA == FLEMING_WOOD_1983_TABLE_II.silica
end

@testset "Fleming & Wood 1983: index step against Table I" begin
    # T-VALIDATION: Bifrost's index step at 1 and 2 wt% against Table I's measured step,
    # within 3√2σ of a measured difference. Covers only the two measured compositions.
    for (table, n_rows) in ((FLEMING_WOOD_1983_TABLE_I.w1, 18),
                            (FLEMING_WOOD_1983_TABLE_I.w2, 15))
        rows = fleming_wood_1983_measured_step(table)
        @test length(rows) == n_rows      # guard: the window selects every in-range row
        for (λ, Δn_measured) in rows
            Δn = fleming_wood_1983_bifrost_step(table.weight_fraction, λ)
            @test abs(Δn - Δn_measured) ≤ FLEMING_WOOD_1983_STEP_TOLERANCE
        end
    end
end
