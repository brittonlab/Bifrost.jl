using Test
using Bifrost
using RecipesBase

@testset "spectrum plot recipe (PlotsRecipesExt)" begin
    cs = SMF28(); f = u.c / 1550e-9

    # T-GUARDRAIL: the Raman gain recipe draws the offset in THz on a modal-
    # gain axis and returns the reduced (x, y) series.
    gs = nl_gain(:raman, cs, f, collect(range(1e12, 20e12; length = 20)), :forward)
    rd = only(RecipesBase.apply_recipe(Dict{Symbol,Any}(), gs))
    @test rd.plotattributes[:xguide] == "frequency shift [THz]"
    @test occursin("gain", rd.plotattributes[:yguide])
    x, y = rd.args
    @test x ≈ gs.offset_Hz ./ 1e12
    @test all(isfinite, y)

    # T-GUARDRAIL: the Brillouin recipe switches the offset axis to GHz.
    bs = nl_gain(:brillouin, cs, f, collect(range(10.6e9, 11.4e9; length = 20)), :back)
    rdb = only(RecipesBase.apply_recipe(Dict{Symbol,Any}(), bs))
    @test rdb.plotattributes[:xguide] == "frequency shift [GHz]"
    xb, _ = rdb.args
    @test xb ≈ bs.offset_Hz ./ 1e9
end
