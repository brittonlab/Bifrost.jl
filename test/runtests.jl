using Test

# The files that test the repository rather than the package, each with what it needs
# that an installed copy, a plain directory with no `.git` and no `.venv`, lacks. On an
# installed copy each is recorded as Broken with its reason. A repository test missing
# from this list errors there instead, which the installed-copy job in CI.yml catches.
const CHECKOUT_TESTS = Dict(
    "test_references" => "lists the tracked files with git",
    "test_pluto_notebooks" => "lists the tracked notebooks with git",
    "test_workspace" => "lists the tracked Project.toml files with git",
    "test_build_cache" => "lists the tracked sources and reads .gitignore with git",
    "test_posted_pdfs" => "lists the tracked posted.toml records with git",
    "test_paper_render" => "runs render.sh, which finds the repository root with git",
    "test_publish_site" => "test_publish_links.py checks source links against git HEAD",
    "test_compare_pypolar" => "calls pypolar in the uv-managed .venv of a checkout",
)

# BIFROST_TEST_CHECKOUT=required stops the run unless the package root is a git checkout,
# so a CI job that sets it cannot pass without the tests above; `absent` stops it if it is.
const CHECKOUT = ispath(joinpath(dirname(@__DIR__), ".git"))
let expected = get(ENV, "BIFROST_TEST_CHECKOUT", "")
    expected in ("", "required", "absent") ||
        error("BIFROST_TEST_CHECKOUT is \"$expected\"; set it to \"required\" or " *
              "\"absent\", or unset it")
    expected == "required" && !CHECKOUT &&
        error("BIFROST_TEST_CHECKOUT=required, but $(dirname(@__DIR__)) is not a git " *
              "checkout, so the repository tests cannot run")
    expected == "absent" && CHECKOUT &&
        error("BIFROST_TEST_CHECKOUT=absent, but $(dirname(@__DIR__)) is a git checkout")
end

const _CHECKOUT_TESTS_SEEN = Set{String}()

function _run_test_file(path)
    name = splitext(basename(path))[1]
    haskey(CHECKOUT_TESTS, name) && push!(_CHECKOUT_TESTS_SEEN, name)
    @testset "$name" begin
        if haskey(CHECKOUT_TESTS, name) && !CHECKOUT
            @info "Not run on an installed copy: $name $(CHECKOUT_TESTS[name])"
            Test.record(Test.get_testset(),
                        Test.Broken(:skipped, "$name $(CHECKOUT_TESTS[name])"))
        else
            include(path)
        end
    end
end

# Run each file as a nested testset so the suite reports failures across files.
@testset "BIFROST" begin
    _run_test_file(joinpath(@__DIR__, "test_verified_curvature.jl"))
    _run_test_file(joinpath(@__DIR__, "test_connector_solve.jl"))
    _run_test_file(joinpath(@__DIR__, "test_connector_arc.jl"))
    _run_test_file(joinpath(@__DIR__, "test_connector_api.jl"))
    _run_test_file(joinpath(@__DIR__, "test_connector_strain.jl"))
    _run_test_file(joinpath(@__DIR__, "test_path_geometry.jl"))
    _run_test_file(joinpath(@__DIR__, "test_path_model.jl"))
    _run_test_file(joinpath(@__DIR__, "test_segment_continuity.jl"))
    _run_test_file(joinpath(@__DIR__, "test_fiber_features.jl"))
    _run_test_file(joinpath(@__DIR__, "test_spin_phase_inference.jl"))
    _run_test_file(joinpath(@__DIR__, "test_spin_forms.jl"))
    _run_test_file(joinpath(@__DIR__, "test_build_site_errors.jl"))
    _run_test_file(joinpath(@__DIR__, "test_bishop_frame.jl"))
    _run_test_file(joinpath(@__DIR__, "test_frame_handover.jl"))
    _run_test_file(joinpath(@__DIR__, "test_path_geometry_perturb.jl"))
    _run_test_file(joinpath(@__DIR__, "test_fiber_thermal.jl"))
    _run_test_file(joinpath(@__DIR__, "test_fiber_tension.jl"))
    _run_test_file(joinpath(@__DIR__, "test_mcm_correctness.jl"))
    _run_test_file(joinpath(@__DIR__, "test_mcm_contract.jl"))
    _run_test_file(joinpath(@__DIR__, "test_particle_sites.jl"))
    _run_test_file(joinpath(@__DIR__, "test_references.jl"))
    _run_test_file(joinpath(@__DIR__, "test_thread_safety.jl"))
    _run_test_file(joinpath(@__DIR__, "test_fiber_twist_validation.jl"))
    _run_test_file(joinpath(@__DIR__, "test_fiber_path_pass3.jl"))
    _run_test_file(joinpath(@__DIR__, "test_fiber_path_generators.jl"))
    _run_test_file(joinpath(@__DIR__, "test_propagation_pins.jl"))
    _run_test_file(joinpath(@__DIR__, "test_utils.jl"))
    _run_test_file(joinpath(@__DIR__, "test_particle_group.jl"))
    _run_test_file(joinpath(@__DIR__, "test_fixture_seed.jl"))
    _run_test_file(joinpath(@__DIR__, "test_group_projection.jl"))
    _run_test_file(joinpath(@__DIR__, "test_propagation_problem.jl"))
    _run_test_file(joinpath(@__DIR__, "test_output_budget_math.jl"))
    _run_test_file(joinpath(@__DIR__, "test_output_budgets.jl"))
    _run_test_file(joinpath(@__DIR__, "test_fiber_immutable.jl"))
    _run_test_file(joinpath(@__DIR__, "test_catenary_resolution.jl"))
    _run_test_file(joinpath(@__DIR__, "test_public_solve_route.jl"))
    _run_test_file(joinpath(@__DIR__, "test_material_properties.jl"))
    _run_test_file(joinpath(@__DIR__, "test_fleming-1983-ao-fluorine-doped-silica.jl"))
    _run_test_file(joinpath(@__DIR__, "test_wei-2003-jncs-fluorine-silica-acoustic.jl"))
    _run_test_file(joinpath(@__DIR__, "test_paddle_transfer.jl"))
    _run_test_file(joinpath(@__DIR__, "test_dgd.jl"))
    _run_test_file(joinpath(@__DIR__, "test_phase_delay.jl"))
    _run_test_file(joinpath(@__DIR__, "test_fiber_cross_section.jl"))
    _run_test_file(joinpath(@__DIR__, "test_birefringence_signs.jl"))
    _run_test_file(joinpath(@__DIR__, "test_fiber_presets.jl"))
    _run_test_file(joinpath(@__DIR__, "test_rotator.jl"))
    _run_test_file(joinpath(@__DIR__, "test_show_methods.jl"))
    _run_test_file(joinpath(@__DIR__, "test_python_boundary.jl"))
    _run_test_file(joinpath(@__DIR__, "test_acoustic_mode.jl"))
    _run_test_file(joinpath(@__DIR__, "test_nonlinear.jl"))
    _run_test_file(joinpath(@__DIR__, "test_nonlinear_samples.jl"))
    _run_test_file(joinpath(@__DIR__, "test_nonlinear_polarization.jl"))
    _run_test_file(joinpath(@__DIR__, "test_validation_deroh2018.jl"))
    _run_test_file(joinpath(@__DIR__, "test_path_integral.jl"))
    _run_test_file(joinpath(@__DIR__, "test_poincare_trace.jl"))
    _run_test_file(joinpath(@__DIR__, "test_solver_convergence.jl"))
    _run_test_file(joinpath(@__DIR__, "test_spun_fiber_closed_form.jl"))
    _run_test_file(joinpath(@__DIR__, "test_laming-1989-jlt-spun-fiber-sensors.jl"))
    _run_test_file(joinpath(@__DIR__, "test_barlow-1981-ao-spun-twisted-fiber.jl"))
    _run_test_file(joinpath(@__DIR__, "test_spun_fiber_modulated.jl"))
    _run_test_file(joinpath(@__DIR__, "test_przhiyalkovskiy-2020-jlt-bent-spun-fiber.jl"))
    _run_test_file(joinpath(@__DIR__, "test_tomita-1986-prl-helical-fiber-rotation.jl"))
    _run_test_file(joinpath(@__DIR__, "test_material_frame.jl"))
    _run_test_file(joinpath(@__DIR__, "test_row_table_per_fiber.jl"))
    _run_test_file(joinpath(@__DIR__,
                            "test_band-2024-arxiv-helical-fiber-geometric-phase.jl"))
    _run_test_file(joinpath(@__DIR__, "test_polarization_math.jl"))
    _run_test_file(joinpath(@__DIR__, "test_plot_recipes.jl"))
    _run_test_file(joinpath(@__DIR__, "test_pluto_notebooks.jl"))
    _run_test_file(joinpath(@__DIR__, "test_workspace.jl"))
    _run_test_file(joinpath(@__DIR__, "test_manual_version.jl"))
    _run_test_file(joinpath(@__DIR__, "test_manual_record.jl"))
    _run_test_file(joinpath(@__DIR__, "test_build_cache.jl"))
    _run_test_file(joinpath(@__DIR__, "test_link_anchors.jl"))
    _run_test_file(joinpath(@__DIR__, "test_posted_pdfs.jl"))
    _run_test_file(joinpath(@__DIR__, "test_paper_render.jl"))
    _run_test_file(joinpath(@__DIR__, "test_publication_pdf.jl"))
    _run_test_file(joinpath(@__DIR__, "test_publish_site.jl"))
    _run_test_file(joinpath(@__DIR__, "cross-platform_tests.jl"))
    _run_test_file(joinpath(@__DIR__, "test_pypolar_python.jl"))
    _run_test_file(joinpath(@__DIR__, "test_compare_pypolar.jl"))
    _run_test_file(joinpath(@__DIR__, "drift", "test_numerical_drift.jl"))
    # T-GUARDRAIL: a name in CHECKOUT_TESTS that no file above carries would skip nothing.
    @testset "CHECKOUT_TESTS names files that run" begin
        @test setdiff(keys(CHECKOUT_TESTS), _CHECKOUT_TESTS_SEEN) == Set()
    end
end
