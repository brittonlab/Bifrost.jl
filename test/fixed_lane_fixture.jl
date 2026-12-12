# Test fixture data from retained scalar projection/build and scheduling primitives.
# Preserve sample order, lowest-index failure tagging and the mean-value nominal build.
function _fixture_realizations(model)
    PI = Bifrost.PathIntegral
    physical_path = model._physical_path
    n = particle_count(model)
    if n === nothing
        fiber = Fiber(model)
        return (; nominal = fiber, samples = [fiber], sampled = false, physical_path)
    end
    samples = PI._map_tasks(1:n) do i
        PI._particle_stage(i) do
            Fiber(scalarize(model, i))
        end
    end
    nominal = Fiber(Bifrost.FiberPath._nominal_realization(model))
    return (; nominal, samples, sampled = true, physical_path)
end

# Fixed-control fixture adapter: one numerical run on realized original lanes.
# No public solve, provenance, lab conversion, refinement, phase or case assembly.
function _fixture_lane_run(physical, wavelength, sensitivity, params;
                           physical_path::Bool)
    FP, PI = Bifrost.FiberPath, Bifrost.PathIntegral
    lanes, nominal = physical.samples, physical.nominal
    # The production policy of `_run_inputs`, for either authoring route: every lane's
    # features, connector joints included, merge onto the nominal grid.
    breaks = FP._ensemble_feature_breakpoints(lanes, nominal)
    rotators = FP._fiber_rotators_lanes(lanes, nominal, breaks)
    return PI._solve_case(
        () -> FP._generator_K_material_lanes(lanes, nominal, wavelength),
        () -> FP._generator_Kω_material_lanes(lanes, nominal, wavelength),
        FP._material_frame_lanes(lanes, nominal),
        FP._material_periods_lanes(lanes, nominal),
        breaks;
        sensitivity, verbose = false, params,
        J0 = PI._lanes_entry(rotators.J0, length(lanes)), jumps = rotators.jumps)
end
