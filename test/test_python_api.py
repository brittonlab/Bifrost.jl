"""Tests of bifrost_py, from a Python user's side.

Run from the repository root with:

    uv run pytest test/test_python_api.py

test/test_python_boundary.jl tests the Julia half of the boundary (`to_python`, the
ASCII names); these tests cover what a Python user sees. One session fixture boots
Julia; expect a few minutes on a cold start.
"""

import ast
import doctest
import json
import keyword
import math
import os
import re
import shutil
import subprocess
import sys
import textwrap
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

SRC = Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC))

import bifrost_py as bf  # noqa: E402
from bifrost_py import _stubs  # noqa: E402

LAMBDA = 1550e-9  # m


@pytest.fixture(scope="session", autouse=True)
def julia_session():
    bf.start()


def _bend_path(radius=0.05, labframe=True):
    path = bf.PathModel()
    bf.straight_b(path, length=0.1, meta=[bf.Nickname("lead-in")])
    bf.bend_b(path, radius=radius, angle=math.pi / 2)
    bf.straight_b(path, length=0.1)
    if labframe:
        bf.labframe_b(path)
    return path


def _fiber(path, **kwargs):
    return bf.solve(bf.FiberModel(path, cross_section=bf.SMF28(), T_ref_K=297.15,
                                  **kwargs))


def _solve(fiber, *quantities, **kwargs):
    return bf.solve(bf.PropagationProblem(fiber, LAMBDA, quantities=quantities), **kwargs)


def _uncertain_bend(n):
    """A 90° bend over n samples whose radii are spaced evenly from 10 to 20 mm. The
    radii are fixed, not drawn, so every run has the same spread between the first and
    last sample, which moves J far more than the solver budget; the draw only declares
    the sample count."""
    group = bf.ParticleGroup()
    bf.newparticle_b(group, "unused", bf.dist.Uniform(0.0, 1.0))
    draw, _ = bf.solve(group, nsamples=n)
    radius = bf.mcm.Particles(np.linspace(0.01, 0.02, n))
    return bf.solve(bf.FiberModel(_bend_path(radius), cross_section=bf.SMF28(),
                                  T_ref_K=297.15), uncertainty=draw)


class TestRuntime:

    def test_import_does_not_boot_julia(self):
        """Importing the package leaves Julia unstarted, so start(threads=...) still
        takes effect. Fires on a module-level juliacall import, or on a package
        __getattr__ that boots on Python's import-machinery probes."""
        code = ("import bifrost_py, bifrost_py.bifrost_py as m, sys; "
                "sys.exit(0 if m._jl is None and 'juliacall' not in sys.modules else 1)")
        result = subprocess.run([sys.executable, "-c", code],
                                env={"PYTHONPATH": str(SRC)}, timeout=120)
        assert result.returncode == 0

    def test_start_is_idempotent(self):
        bf.start()
        with pytest.raises(RuntimeError):
            bf.start(instantiate=False)

    def test_dir_lists_python_spellings(self):
        names = dir(bf)
        for name in ["PathModel", "labframe_b", "solve", "generator_Kw", "mcm", "dist"]:
            assert name in names

    def test_every_name_is_a_python_identifier(self):
        """Fires when an export spells as a Python keyword (a bare `λ` becomes
        `lambda`) or as something attribute syntax cannot reach."""
        for name in bf.forwarded_names() + dir(bf.dist):
            assert name.isidentifier() and not keyword.iskeyword(name), name

    def test_help_shows_julia_docstring(self):
        """A forwarded function carries its Julia docstring, so help() shows it."""
        assert "labframe!(path::PathModel" in bf.labframe_b.__doc__
        assert "PropagationProblem" in bf.solve.__doc__

    def test_doc_prints_julia_docstrings(self, capsys):
        """bf.doc prints the docstring of a type, a function or a submodule, and refuses
        a Python object."""
        for obj, expected in [(bf.PathModel, "PathModel()"),
                              (bf.labframe_b, "labframe!(path::PathModel"),
                              (bf.dist.Normal, "Normal(")]:
            bf.doc(obj)
            assert expected in capsys.readouterr().out
        bf.doc(bf.Canonical)
        assert capsys.readouterr().out.strip()
        with pytest.raises(TypeError, match="did not come from Julia"):
            bf.doc(bf.mcm.Particles)

    def test_python_names_do_not_shadow_julia_names(self):
        """The package's own names (start, doc, mcm, ...) would hide a Bifrost export of
        the same spelling; fires when Bifrost gains such an export."""
        assert not set(bf.__all__) & set(bf.forwarded_names())

    def test_julia_base_is_not_forwarded(self):
        for name in ["println", "pyconvert", "eval"]:
            with pytest.raises(AttributeError):
                getattr(bf, name)
        with pytest.raises(AttributeError):
            bf.dist.println

    def test_types_take_ascii_keywords(self):
        """Types pass through unwrapped, so their keywords are not mapped. Fires when an
        exported constructor gains a Unicode keyword, which then needs a wrapper."""
        jl = bf.bifrost_py._julia()
        for name in bf.forwarded_names():
            obj = getattr(bf, name)
            if isinstance(obj, type(jl.Bifrost.PathModel)) and jl.isa(obj, jl.Type):
                spellings = jl.Bifrost.python_keywords(obj)
                assert all(str(k) == str(v) for k, v in spellings.items()), name

    def test_load_plots_forwards_plots_exports(self):
        with pytest.raises(AttributeError, match="load_plots"):
            bf.collect_adaptive_steps
        bf.load_plots()
        assert callable(bf.collect_adaptive_steps)

    def test_every_julia_export_is_reachable(self):
        """Every name Julia's own `names` lists for Bifrost and Bifrost.Plots is reachable
        on bf, and for Distributions and TruncatedDistributions on bf.dist, under its
        Python spelling, as the same Julia object for a function, type or module. Starting
        from Julia's list rather than the bridge's, this fires when the bridge omits an
        export. The spelling comes from the bridge's own python_name, so a wrong spelling
        is caught by the tests that pin spellings, such as straight! -> straight_b."""
        bf.load_plots()
        jl = bf.bifrost_py._julia()
        same = jl.seval("(a, b) -> a === b")
        guests = [(bf, [jl.Bifrost, jl.Bifrost.Plots]),
                  (bf.dist, [jl.Bifrost.Utils.Distributions,
                             jl.Bifrost.Utils.TruncatedDistributions])]
        unreachable, different = [], []
        checked = 0
        for namespace, modules in guests:
            for module in modules:
                for name in jl.names(module):
                    spelling = str(jl.Bifrost.python_name(name))
                    expected = jl.getproperty(module, name)
                    try:
                        found = getattr(namespace, spelling)
                    except AttributeError:
                        unreachable.append(f"{module}.{name} as {spelling}")
                        continue
                    checked += 1
                    if jl.isa(expected, jl.Function):
                        found = found._julia
                    elif jl.isa(expected, jl.Module):
                        found = found._modules()[0]
                    elif not jl.isa(expected, jl.Type):
                        continue
                    if not same(found, expected):
                        different.append(f"{module}.{name} as {spelling}")
        assert unreachable == [] and different == []
        assert checked > 500
        assert same(bf.straight_b._julia, jl.Bifrost.straight_b)  # juliacall's own `_b`


class TestEditorStubs:
    """bf.start() writes the editor stubs, which are not in Git, and rewrites them when
    Bifrost's Julia sources change. CI starts from a checkout without them."""

    def test_start_wrote_stubs_for_this_checkout(self):
        """The stub that startup left parses, carries this checkout's fingerprint, and
        declares every Bifrost export under its Python spelling."""
        jl = bf.bifrost_py._julia()
        assert _stubs.stored_fingerprint() == _stubs.fingerprint(SRC.parent)
        tree = ast.parse(_stubs.STUB_PATH.read_text(encoding="utf-8"))
        declared = {node.name for node in tree.body
                    if isinstance(node, (ast.FunctionDef, ast.ClassDef))}
        declared |= {node.target.id for node in tree.body
                     if isinstance(node, ast.AnnAssign)}
        exports = {str(k) for k in jl.Bifrost.python_names(jl.Bifrost).keys()}
        assert exports - declared == set()

    def test_refresh_writes_only_a_missing_or_stale_stub(self, tmp_path):
        jl = bf.bifrost_py._julia()
        stub = tmp_path / "__init__.pyi"
        assert _stubs.refresh(jl, SRC.parent, stub)            # missing
        assert not _stubs.refresh(jl, SRC.parent, stub)        # current
        stub.write_text("# fingerprint: stale\n", encoding="utf-8")
        assert _stubs.refresh(jl, SRC.parent, stub)            # stale
        assert _stubs.stored_fingerprint(stub) == _stubs.fingerprint(SRC.parent)
        ast.parse(stub.read_text(encoding="utf-8"))
        assert list(tmp_path.glob("*.tmp")) == []

    def test_fingerprint_follows_the_julia_sources(self, tmp_path):
        """An edited or added Julia source changes the fingerprint; a file elsewhere in
        the project does not."""
        (tmp_path / "src" / "geometry").mkdir(parents=True)
        source = tmp_path / "src" / "geometry" / "path.jl"
        source.write_text("f() = 1\n", encoding="utf-8")
        before = _stubs.fingerprint(tmp_path)
        (tmp_path / "README.md").write_text("notes\n", encoding="utf-8")
        assert _stubs.fingerprint(tmp_path) == before
        source.write_text("f() = 2\n", encoding="utf-8")
        edited = _stubs.fingerprint(tmp_path)
        assert edited != before
        (tmp_path / "src" / "extra.jl").write_text("g() = 1\n", encoding="utf-8")
        assert _stubs.fingerprint(tmp_path) != edited

    def test_start_refreshes_a_stale_stub(self, tmp_path):
        """T-GUARDRAIL: a project that depends on Bifrost refreshes the stub from the
        Bifrost sources Julia loads."""
        source = json.dumps(SRC.parent.as_posix(), ensure_ascii=False)
        (tmp_path / "Project.toml").write_text(
            '[deps]\nBifrost = "94b252b5-e259-4c09-a257-2d20bce7d594"\n'
            f'[sources]\nBifrost.path = {source}\n', encoding="utf-8")
        package = shutil.copytree(SRC / "bifrost_py", tmp_path / "bifrost_py")
        stub = package / "__init__.pyi"
        stub.write_text("# fingerprint: stale\n", encoding="utf-8")
        code = "import bifrost_py, sys; bifrost_py.start(project=sys.argv[1])"
        result = subprocess.run([sys.executable, "-c", code, str(tmp_path)],
                                env={**os.environ, "PYTHONPATH": str(tmp_path)},
                                timeout=1200, capture_output=True, text=True)
        assert result.returncode == 0, result.stderr[-2000:]
        assert _stubs.stored_fingerprint(stub) == _stubs.fingerprint(SRC.parent)


class TestPresentation:

    def test_jones_matrix_is_julia_jones_matrix(self):
        """A solution's Jones matrix is a polarization operator, so it stays a Julia
        `JonesMatrix`; numpy reads its entries."""
        J = _solve(_fiber(_bend_path()), "J").J
        assert not isinstance(J, np.ndarray)
        assert bf.mueller(J) is not None
        entries = np.asarray(J)
        assert entries.dtype == np.complex128 and entries.shape == (2, 2)

    def test_polarization_value_stays_julia(self):
        """A polarization state reaches Python as itself, so it can be handed back to
        Bifrost; numpy reads its entries."""
        state = bf.stokes(bf.JonesVector([1.0, 1j]))
        assert not isinstance(state, np.ndarray)
        assert bf.dop(state) == pytest.approx(1.0)
        assert np.asarray(state) == pytest.approx([2.0, 0.0, 0.0, -2.0])

    def test_not_computed_field_raises(self):
        solution = _solve(_fiber(_bend_path()), "J")
        with pytest.raises(AttributeError, match="dgd was not computed"):
            solution.dgd
        assert not hasattr(solution, "J_dw")
        assert "dgd=<not computed>" in repr(solution)

    def test_results_are_records_with_numpy_arrays(self):
        """A sampled path, a cross-section report and a nonlinear spectrum come back as
        records whose arrays are numpy arrays, so numpy's methods and arithmetic work."""
        path = bf.PathModel()
        bf.straight_b(path, length=1.0)
        bf.bend_b(path, radius=0.05, angle=1.0)
        fiber = _fiber(path)
        centerline = bf.sample_path(fiber.path, 0.0, bf.s_end(fiber.path), fidelity=1.0)
        assert isinstance(centerline.samples[0].position, np.ndarray)
        assert np.array([s.position for s in centerline.samples]).shape[1] == 3
        report = bf.cross_section_report(bf.SMF28(), lambda_m=1310e-9)
        assert report.lambda_m == 1310e-9 and report.is_single_mode in (True, False)
        spectrum = bf.nl_gain("raman", bf.SMF28(), 2.998e8 / LAMBDA,
                              np.linspace(1e12, 20e12, 5), "forward")
        assert spectrum.kind == "raman" and (2 * spectrum.gain).max() > 0.0

    def test_records_are_attribute_objects(self):
        solution = _solve(_fiber(_bend_path()), "J")
        assert solution.lambda_m == LAMBDA
        assert isinstance(solution.stats, list)
        assert isinstance(solution.stats[0].intervals[0].accepted_steps, int)

    def test_julia_objects_pass_back(self):
        fiber = _fiber(_bend_path(labframe=False))
        expected = 0.2 + 0.05 * math.pi / 2
        assert bf.path_length(fiber.path) == pytest.approx(expected, rel=1e-12)

    def test_unicode_keyword_both_spellings(self):
        ascii_report = bf.cross_section_report(bf.SMF28(), lambda_m=1310e-9)
        greek_report = bf.cross_section_report(bf.SMF28(), λ_m=1310e-9)
        assert str(ascii_report) == str(greek_report)


class TestConversion:

    def test_meta_python_list(self):
        path = bf.PathModel()
        bf.straight_b(path, length=0.5, meta=[bf.Nickname("first")])
        fiber = _fiber(path)
        # Julia vectors are 1-indexed; juliacall indexes them from 0.
        assert bf.segment_nickname(fiber.path.seg[0].segment) == "first"

    def test_meta_string_symbol(self):
        path = bf.PathModel()
        bf.straight_b(path, length=1.0, meta=[bf.MetaAdd("length", -0.4)])
        assert bf.path_length(_fiber(path).path) == pytest.approx(0.6, rel=1e-12)

    def test_bad_meta_entry_named(self):
        with pytest.raises(Exception, match=r"straight!: meta\[2\]"):
            bf.straight_b(bf.PathModel(), length=1.0, meta=[bf.Nickname("a"), 3])

    def test_path_meta_rejected(self):
        """Meta belongs on segments; a path as a whole takes none, from Python too."""
        with pytest.raises(Exception, match=r"PathModel: a path takes no meta"):
            bf.PathModel(meta=[bf.Nickname("whole path")])

    def test_string_quantities(self):
        solution = _solve(_fiber(_bend_path()), "J", "J_dw")
        assert solution.J_dw.shape == (2, 2)

    def test_particles_cross_in_order(self):
        """Samples keep their order in each direction. Fires on a reversed or shuffled
        sample axis in `_present` or in the conversion rule; a round trip alone cannot,
        because it would undo its own reordering."""
        jl = bf.bifrost_py._julia()
        samples = [1.0, 2.0, 5.0]
        out = bf.bifrost_py._present(jl.Bifrost.Particles(jl.seval("[1.0, 2.0, 5.0]")))
        assert isinstance(out, bf.mcm.Particles) and list(out.particles) == samples
        samples_of = jl.seval("p -> collect(p.particles)")
        assert list(samples_of(bf.mcm.Particles(samples))) == samples

    def test_symbol_arguments_take_strings(self):
        """Julia Symbol arguments are passed as strings: a nonlinear kind, direction and
        model, a matrix-construction option, and an effective-area variant."""
        xs = bf.SMF28()
        f_Hz = 2.998e8 / 1550e-9
        assert bf.nl_gain("raman", xs, f_Hz, 13.2e12, "forward", model="hc") > 0.0
        spectrum = bf.nl_gain("brillouin", xs, f_Hz, [10.8e9, 10.9e9], "back")
        assert np.asarray(spectrum.gain).shape == (2,)
        assert bf.JonesMatrix([[1, 0], [0, 1]], "is_unitary") is not False
        V = bf.normalized_frequency(xs, 1550e-9, 297.15)
        assert bf.aeff(V) < bf.aeff(V, variant="marcuse_gaussian")

    def test_nested_list_becomes_matrix(self):
        """A list of equal-length lists of reals is a Julia matrix, one row per inner
        list; a ragged one stays a list, so Julia's own checks reject it."""
        jl = bf.bifrost_py._julia()
        describe = jl.seval("x -> (string(typeof(x)), x isa Matrix ? x[1, 2] : nothing)")
        assert tuple(describe([[1, 2.5], [3, 4]])) == ("Matrix{Float64}", 2.5)
        assert str(describe([[1.0, 2.0], [3.0]])[0]).startswith("PyList")
        joint = bf.dist.MvNormal([0.0, 1.005], [[0.25, 0.00015], [0.00015, 2.5e-7]])
        assert np.allclose(np.asarray(bf.dist.cov(joint)),
                           [[0.25, 0.00015], [0.00015, 2.5e-7]])

    def test_particles_arithmetic(self):
        """Arithmetic acts sample by sample and returns Particles; sizes must match, and
        a numpy array is refused because it carries no sample alignment."""
        L = bf.mcm.Particles([1.0, 2.0, 4.0])
        M = bf.mcm.Particles([0.5, 1.0, 2.0])
        cases = {"2 * L": (2 * L, [2.0, 4.0, 8.0]), "L + M": (L + M, [1.5, 3.0, 6.0]),
                 "1 - L": (1 - L, [0.0, -1.0, -3.0]), "2 / L": (2 / L, [2.0, 1.0, 0.5]),
                 "L ** 2": (L ** 2, [1.0, 4.0, 16.0]), "-L": (-L, [-1.0, -2.0, -4.0]),
                 "np.float64(3) * L": (np.float64(3) * L, [3.0, 6.0, 12.0])}
        for label, (result, expected) in cases.items():
            assert isinstance(result, bf.mcm.Particles), label
            assert list(result.particles) == expected, label
        with pytest.raises(ValueError, match="cannot combine 3 samples with 1"):
            L + bf.mcm.Particles([1.0])
        with pytest.raises(TypeError):
            np.array([1.0, 2.0, 3.0]) * L

    def test_particles_arithmetic_goes_back_in(self):
        """A value computed from a draw still belongs to it: sample k of the fiber has
        twice sample k's drawn length."""
        group = bf.ParticleGroup()
        bf.newparticle_b(group, "length_m", bf.dist.Uniform(0.9, 1.1))
        draw, length_m = bf.solve(group, nsamples=3)
        path = bf.PathModel()
        bf.straight_b(path, length=2 * length_m)
        fiber = _fiber_uncertain(path, draw)
        for k, expected in enumerate(length_m.particles):
            assert bf.path_length(bf.scalarize(fiber, k + 1).path) == 2 * expected

    def test_particles_statistics_match_julia(self):
        """mean and std agree with MonteCarloMeasurements' pmean and pstd, which
        divides by n - 1."""
        jl = bf.bifrost_py._julia()
        jl.seval("import MonteCarloMeasurements")
        stats = jl.seval("p -> (MonteCarloMeasurements.pmean(p), "
                         "MonteCarloMeasurements.pstd(p))")
        samples = bf.mcm.Particles([1.0, 2.0, 4.0, 7.0])
        mean, std = stats(samples)
        assert samples.mean == pytest.approx(mean, rel=1e-15)
        assert samples.std == pytest.approx(std, rel=1e-15)

    def test_box_truncated_joint_draw(self):
        """bf.dist reaches TruncatedDistributions: the Uncertainty page's bounded joint
        draw stays inside its box, and a name both packages export resolves."""
        joint = bf.dist.BasicBoxTruncatedMvNormal(
            np.array([0.0, 1.005]), np.array([[0.25, 0.00015], [0.00015, 2.5e-7]]),
            np.array([-1.0, 1.002]), np.array([1.0, 1.008]))
        group = bf.ParticleGroup()
        bf.newparticle_b(group, ("temperature_shift", "axis_ratio"), joint)
        draw, shift, ratio = bf.solve(group, nsamples=200)
        assert -1.0 <= shift.particles.min() and shift.particles.max() <= 1.0
        assert 1.002 <= ratio.particles.min() and ratio.particles.max() <= 1.008
        assert bf.dist.mean is not None   # a name both packages export

    def test_seeded_random_rotator(self):
        """`rotator_random` takes an integer seed, since Python cannot make a Julia
        random-number generator; the same seed gives the same rotator."""
        first = bf.Canonical.rotator_random(7)
        assert str(first) == str(bf.Canonical.rotator_random(7))
        assert str(first) != str(bf.Canonical.rotator_random(8))
        path = bf.PathModel()
        bf.rotator_b(path, first)

    def test_draw_goes_back_in(self):
        """A drawn value comes back as mcm.Particles and goes back in unchanged: sample
        k of the realized fiber has sample k's length."""
        group = bf.ParticleGroup()
        bf.newparticle_b(group, "length_m", bf.dist.Uniform(0.9, 1.1))
        draw, length_m = bf.solve(group, nsamples=4)
        assert isinstance(length_m, bf.mcm.Particles) and length_m.n == 4
        path = bf.PathModel()
        bf.straight_b(path, length=length_m)
        fiber = _fiber_uncertain(path, draw)
        for k, expected in enumerate(length_m.particles):
            sample = bf.scalarize(fiber, k + 1)                   # 1-based
            assert bf.path_length(sample.path) == expected

    def test_python_particles_convert(self):
        group = bf.ParticleGroup()
        bf.newparticle_b(group, "unused", bf.dist.Normal(0.0, 1.0))
        draw, _ = bf.solve(group, nsamples=2)
        path = bf.PathModel()
        bf.bend_b(path, radius=bf.mcm.Particles([0.05, 0.06]), angle=1.0)
        assert bf.particle_count(bf.FiberModel(path, cross_section=bf.SMF28(),
                                               T_ref_K=297.15)) == 2
        assert bf.path_length(bf.scalarize(_fiber_uncertain(path, draw), 2).path) == \
            pytest.approx(0.06, rel=1e-12)

    def test_namespace_converts_to_named_tuple(self):
        """A SimpleNamespace is a Julia NamedTuple, here the sinusoidal spin. Julia's
        own check rejects a namespace with the fields in another order."""
        spin = SimpleNamespace(offset=1.0, amplitude=2.0, wavenumber=3.0, phase=0.0)
        _fiber(_bend_path(), spin=spin)
        with pytest.raises(Exception, match="spin must be"):
            _fiber(_bend_path(), spin=SimpleNamespace(amplitude=2.0, offset=1.0,
                                                      wavenumber=3.0, phase=0.0))

    @pytest.mark.parametrize("rate", [lambda m: 3.0 * math.sin(m), math.sin, np.sin],
                             ids=["lambda", "builtin", "ufunc"])
    def test_python_callable_spin_rate_is_rejected(self, rate):
        """T-GUARDRAIL: spin is a constant or the named sinusoid, never a callable."""
        with pytest.raises(Exception, match="spin!: rate must be"):
            bf.spin_b(bf.PathBuilder(), rate=rate)

    def test_python_sinusoidal_spin_rate(self):
        """T-PHYSICS: a rate A·sin(m) from the run start integrates to the spin phase
        A·(1 − cos s). Tolerance: arbitrary, dominated by rounding of the closed form."""
        pb = bf.PathBuilder()
        bf.spin_b(pb, rate=SimpleNamespace(offset=0.0, amplitude=3.0, wavenumber=1.0,
                                           phase=0.0))
        bf.straight_b(pb, length=2.0)
        s = 1.7
        assert abs(bf.spin_phase(bf.build(pb), s) - 3.0 * (1.0 - math.cos(s))) < 1e-12


def _fiber_uncertain(path, draw):
    model = bf.FiberModel(path, cross_section=bf.SMF28(), T_ref_K=297.15)
    return bf.solve(model, uncertainty=draw)


class TestPhysics:

    def test_jones_matrix_is_unitary(self):
        """T-PHYSICS: propagation is lossless, so |det J| = 1. Tolerance: arbitrary,
        dominated by the default output budget J = 1°."""
        J = _solve(_fiber(_bend_path()), "J").J
        assert abs(abs(np.linalg.det(J)) - 1.0) < 1e-8

    def test_straight_circular_fiber_has_no_dgd(self):
        """T-PHYSICS: a straight fiber with a circular core has no birefringence, so no
        DGD. Tolerance: 1 as, far below the default J_dw budget of 0.1 fs."""
        path = bf.PathModel()
        bf.straight_b(path, length=1.0)
        assert _solve(_fiber(path), "dgd").dgd < 1e-18

    def test_bend_dgd_grows_as_radius_shrinks(self):
        """T-PHYSICS: bend birefringence scales as 1/R² over a quarter-turn length πR/2,
        so the DGD of a quarter-turn bend grows as R shrinks."""
        dgd = []
        for radius in [0.04, 0.02, 0.01]:
            path = bf.PathModel()
            bf.bend_b(path, radius=radius, angle=math.pi / 2)
            dgd.append(_solve(_fiber(path), "dgd").dgd)
        assert dgd[0] < dgd[1] < dgd[2]


class TestEnsembles:

    def test_ensemble_shapes(self):
        n = 5
        solution = _solve(_uncertain_bend(n), "J", "J_dw")
        assert solution.J.shape == solution.J_dw.shape == (2, 2, n)
        assert solution.J.dtype == np.complex128
        dgd = _solve(_uncertain_bend(n), "dgd").dgd
        assert isinstance(dgd, bf.mcm.Particles) and dgd.n == n

    def test_samples_match_scalar_solves(self):
        """Sample k of the (2, 2, n) array is sample k of the fiber: each reproduces
        the solve of `scalarize(fiber, k)`. Fires on a transposed or shuffled sample
        axis. Tolerance: arbitrary, dominated by the output budget J = 1e-6 rad that
        both solves meet; the samples differ from one another by far more."""
        n = 4
        budgets = bf.OutputBudgets(J=1e-6)
        fiber = _uncertain_bend(n)
        J = _solve(fiber, "J", budgets=budgets).J
        for k in range(n):
            J_k = _solve(bf.scalarize(fiber, k + 1), "J", budgets=budgets).J
            assert np.allclose(J[:, :, k], J_k, atol=1e-5)
        assert np.abs(J[:, :, 0] - J[:, :, n - 1]).max() > 1e-2


DEMOS = sorted((SRC.parent / "docs" / "python").glob("*.py"))


@pytest.mark.parametrize("demo", DEMOS, ids=[d.name for d in DEMOS])
def test_demo_runs(demo):
    """Every Python demo runs to the end, plots drawn off screen."""
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONPATH": str(SRC)}
    result = subprocess.run([sys.executable, str(demo)], env=env, timeout=1200,
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr[-2000:]


def _check_claims(code):
    """Return example `code` with each line `expr  # (tuple) ...` turned into
    `assert (expr) == (tuple)`, so a stated shape is checked, not only shown."""
    return re.sub(r"^(\S[^#\n]*?)\s+#\s+(\([^)]*\)).*$", r"assert (\1) == \2, \2",
                  code, flags=re.MULTILINE)


def test_python_page_runs():
    """The Python blocks of the manual's Python page run in order, as one program, with
    the shapes their comments state checked (see `_check_claims`)."""
    page = (SRC.parent / "docs" / "src" / "python.md").read_text(encoding="utf-8")
    blocks = re.findall(r"```python\n(.*?)```", page, flags=re.DOTALL)
    code = _check_claims("\n".join(blocks))
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONPATH": str(SRC)}
    result = subprocess.run([sys.executable, "-c", code], env=env, timeout=1200,
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr[-2000:]


def test_package_docstring_examples_run():
    """The examples in bifrost_py's own docstrings run and show what they claim: the
    package docstring's literal blocks run in order, as one program, with the shapes
    their comments state checked; and the doctests of bifrost_py.mcm pass. Fires on an
    example that runs but claims a wrong shape."""
    blocks = re.findall(r"::\n\n((?:    .*\n|\n)+)", bf.__doc__)
    code = _check_claims(textwrap.dedent("".join(blocks)))
    assert code.count("assert ") >= 2
    exec(compile(code, "bifrost_py docstring", "exec"), {})
    failures, attempted = doctest.testmod(bf.mcm, extraglobs={"bf": bf})[:2]
    assert attempted > 0 and failures == 0
