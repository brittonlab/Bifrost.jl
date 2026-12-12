using Bifrost

xs = SMF28(ellipticity_axis_ratio = 1.01)

path = PathModel() # lab origin, along +x
helix!(path; radius = 0.08, pitch = 0.002, turns = 20,
      meta = [Nickname("spool")])
straight!(path; length = 1.0, twist = 0.5) # rad/m
catenary!(path; a = 5.0, length = 6.0,
          meta = [MetaAdd(:T_K, 3.0)]) # +3 K
bend!(path; radius = 0.05, angle = π/2,
      axis_angle = π/4,
      meta = [MetaAdd(:tension, 0.5)]) # 0.5 N
labframe!(path) # to the output port

model = FiberModel(path; cross_section = xs,
      T_ref_K = 293.15, spin = 2π) # 1 turn/m
fiber = solve(model)
problem = PropagationProblem(fiber, 1550e-9;
      quantities = (:J, :J_dw))
budgets = OutputBudgets(J = deg2rad(1), J_dw = 0.1e-15)
solution = solve(problem; budgets)
dgd = PolarizationMath.dgd(solution.J, solution.J_dw)
