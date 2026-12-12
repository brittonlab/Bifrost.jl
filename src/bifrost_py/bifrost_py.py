"""Runtime and forwarder for the bifrost_py Python package.

This module owns the Julia runtime (locating Julia, activating the Bifrost project,
loading ``Bifrost``) and the one generic forwarder through which every Julia name
reaches Python.

- ``start()`` boots Julia and refreshes the editor stubs (``_stubs``); any other access
  boots it with the defaults.
- ``__getattr__`` (PEP 562) forwards an attribute to the names ``Bifrost`` exports, and
  to those of ``Bifrost.Plots`` once ``load_plots()`` has run. ``dist`` forwards to the
  names ``Distributions`` and ``TruncatedDistributions`` export. Nothing else in Julia is
  reachable.
- Values convert by type, with the rules in Julia: Python values become Julia values
  through ``Bifrost._register_python_rules``, and results come back through
  ``Bifrost.to_python``. This module presents them the Python way: numeric arrays as
  numpy arrays, records as attribute objects, and every name in ASCII. A polarization
  state or operator stays a Julia object.

Environment variables
---------------------
PYTHON_JULIAPKG_EXE
    The Julia executable; defaults to ``julia`` on ``PATH``.
PYTHON_JULIACALL_THREADS
    The Julia thread count; read once, when Julia starts.
"""

import os
import shutil
from pathlib import Path
from typing import Optional

REPO = Path(__file__).resolve().parents[2]

_jl = None
_start_kwargs = None
_plots_loaded = False
_julia_doc = None


def julia_exe() -> str:
    """Return the Julia executable for this Python process.

    ``PYTHON_JULIAPKG_EXE`` wins; otherwise ``julia`` on ``PATH``, which is then written
    to ``PYTHON_JULIAPKG_EXE`` for juliacall.

    Raises
    ------
    FileNotFoundError
        If neither names a Julia executable.
    """
    julia = os.environ.get("PYTHON_JULIAPKG_EXE") or shutil.which("julia")
    if julia is None:
        raise FileNotFoundError(
            "No `julia` found on PATH and PYTHON_JULIAPKG_EXE is not set. "
            "Install Julia (e.g. via juliaup).")
    os.environ["PYTHON_JULIAPKG_EXE"] = julia
    return julia


def start(*, threads: Optional[str | int] = None, instantiate: bool = True,
          project: Optional[str | os.PathLike] = None):
    """Boot Julia with the Bifrost project and load ``Bifrost``.

    Then write the editor stubs, ``__init__.pyi`` beside this module, if they are missing
    or were generated from other Julia sources. Calling it again with the same arguments
    does nothing.

    Parameters
    ----------
    threads : str or int, optional
        Julia thread count, such as ``4`` or ``"auto"``. Takes effect only if juliacall
        has not been imported yet.
    instantiate : bool
        Run ``Pkg.instantiate()`` after activating the project.
    project : str or path-like, optional
        The Julia project directory, holding ``Project.toml``. Defaults to this
        repository's root.

    Raises
    ------
    RuntimeError
        If called again with different arguments.
    FileNotFoundError
        If the project has no ``Project.toml``, or no Julia executable is found.
    """
    global _jl, _start_kwargs, _julia_doc
    project_path = Path(project).resolve() if project is not None else REPO
    kwargs = {"threads": threads, "instantiate": instantiate, "project": str(project_path)}
    if _jl is not None:
        if kwargs != _start_kwargs:
            raise RuntimeError(f"bifrost_py.start already called with {_start_kwargs}; "
                               f"cannot restart with {kwargs}.")
        return
    if not (project_path / "Project.toml").is_file():
        raise FileNotFoundError(f"No Project.toml in {project_path}; pass project=<path>.")

    julia_exe()
    os.environ.setdefault("PYTHON_JULIACALL_HANDLE_SIGNALS", "yes")
    if threads is not None:
        os.environ.setdefault("PYTHON_JULIACALL_THREADS", str(threads))
    from juliacall import Main as jl

    jl.seval(f'import Pkg; Pkg.activate(raw"{project_path}"; io = devnull)')
    if instantiate:
        jl.seval("Pkg.instantiate()")
    jl.seval("using Bifrost")
    jl.Bifrost._register_python_rules(jl.PythonCall)
    _julia_doc = jl.seval("f -> string(Base.Docs.doc(f))")
    _jl, _start_kwargs = jl, kwargs
    from . import _stubs
    _stubs.refresh(jl, jl.pkgdir(jl.Bifrost))


def _julia():
    if _jl is None:
        start()
    return _jl


def info() -> None:
    """Print the Bifrost project, the Julia executable, and whether Julia has started."""
    if _jl is None:
        print("Julia has not started; call bifrost_py.start() or use any Bifrost name.")
        return
    print(f"Bifrost project:  {_start_kwargs['project']}")
    print(f"Julia executable: {julia_exe()}")


def load_plots() -> None:
    """Load ``Bifrost.Plots``, the developer diagnostics, making its names reachable."""
    global _plots_loaded
    _julia().seval("using Bifrost.Plots")
    _plots_loaded = True
    _bifrost._names = None


class _Guest:
    """The exported names of some Julia modules, as Python attributes.

    A name is looked up by its Python spelling (``Bifrost.python_guest_names``). A function
    comes back wrapped by ``_forward``, a module as another ``_Guest``, a type as the
    Julia type itself, and any other value through ``_present``.
    """

    def __init__(self, label, modules):
        self._label = label
        self._modules = modules        # () -> list of Julia modules
        self._names = None             # Python spelling -> (module, Julia name)

    def _lookup(self):
        if self._names is None:
            jl = _julia()
            guest_names = jl.Bifrost.python_guest_names(*self._modules())
            self._names = {str(py): (module, str(julia))
                           for py, (module, julia) in guest_names.items()}
        return self._names

    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        found = self._lookup().get(name)
        if found is None:
            hint = ("" if self is not _bifrost or _plots_loaded
                    else " Names from Bifrost.Plots need load_plots() first.")
            raise AttributeError(f"{self._label} exports no name '{name}'.{hint}")
        jl = _julia()
        obj = jl.getproperty(found[0], jl.Symbol(found[1]))
        if jl.isa(obj, jl.Module):
            return _Guest(f"{self._label}.{name}", lambda: [obj])
        if jl.isa(obj, jl.Function):
            return _forward(name, obj)
        if jl.isa(obj, jl.Type):
            return obj
        return _present(jl.Bifrost.to_python(obj))

    def __dir__(self):
        return sorted(self._lookup()) if _jl is not None else []


def _forward(name, f):
    """Wrap the Julia function ``f``: ASCII keywords in, Python values out, and Julia's
    docstring as the wrapper's, for ``help()``."""
    jl = _julia()
    keywords = {str(k): str(v) for k, v in jl.Bifrost.python_keywords(f).items()}

    def forwarded(*args, **kwargs):
        kwargs = {keywords.get(k, k): v for k, v in kwargs.items()}
        return _present(jl.Bifrost.to_python(f(*args, **kwargs)))

    forwarded.__name__ = forwarded.__qualname__ = name
    forwarded.__doc__ = str(_julia_doc(f))
    forwarded._julia = f
    return forwarded


class _Record:
    """A Julia result record, its fields as attributes.

    A field holding a ``NotComputedError``, a quantity that was not requested, raises
    ``AttributeError`` with Julia's message instead of returning a value.
    """

    __slots__ = ("__dict__", "_not_computed")

    def __init__(self, fields, not_computed):
        self.__dict__.update(fields)
        self._not_computed = not_computed

    def __getattr__(self, name):
        raise AttributeError(self._not_computed.get(name, name))

    def __repr__(self):
        shown = [f"{k}={v!r}" for k, v in self.__dict__.items()]
        shown += [f"{k}=<not computed>" for k in self._not_computed]
        return f"Record({', '.join(shown)})"


def _present(x):
    """Present a value returned by ``to_python`` the Python way.

    A scalar ensemble becomes ``mcm.Particles``; an array takes the form
    ``Bifrost._python_array_form`` names: a numeric array a numpy array, copied so it
    outlives the Julia value, another vector a list, and a polarization state or operator
    the Julia value itself; a ``NamedTuple`` becomes a ``_Record``;
    a ``Symbol`` a string. Anything else passes through: the numbers, strings, tuples,
    and ``None`` juliacall already converted, and Julia objects such as a ``Fiber``.
    """
    import juliacall
    import numpy as np
    from ._mcm import Particles

    if isinstance(x, tuple):
        return tuple(_present(v) for v in x)
    if not isinstance(x, juliacall.ValueBase):
        return x
    jl = _julia()
    if jl.Bifrost._mcm_is_particles(x):
        return Particles(np.array(x.particles))
    if isinstance(x, juliacall.ArrayValue):
        form = str(jl.Bifrost._python_array_form(x))
        if form == "numpy":
            return np.array(x)
        if form == "list":
            return [_present(v) for v in x]
        return x
    if jl.isa(x, jl.NamedTuple):
        fields, not_computed = {}, {}
        for k in jl.keys(x):
            v = jl.getproperty(x, k)
            if jl.isa(v, jl.Bifrost.NotComputedError):
                not_computed[str(k)] = str(jl.sprint(jl.showerror, v))
            else:
                fields[str(k)] = _present(v)
        return _Record(fields, not_computed)
    if jl.isa(x, jl.Symbol):
        return str(x)
    return x


def _bifrost_modules():
    jl = _julia()
    return [jl.Bifrost, jl.Bifrost.Plots] if _plots_loaded else [jl.Bifrost]


_bifrost = _Guest("Bifrost", _bifrost_modules)
dist = _Guest("Distributions or TruncatedDistributions",
              lambda: [_julia().Bifrost.Utils.Distributions,
                       _julia().Bifrost.Utils.TruncatedDistributions])


def __getattr__(name: str):
    """Forward ``name`` to Bifrost's exports (PEP 562).

    Underscore names are never forwarded, so Python's import machinery probing
    ``__path__`` and the like does not boot Julia.
    """
    if name.startswith("_"):
        raise AttributeError(name)
    return getattr(_bifrost, name)


def doc(obj) -> None:
    """Print the Julia docstring of something reached through ``bf`` or ``bf.dist``.

    ``obj`` is a function, a type, a submodule, or a Julia value, as in
    ``bf.doc(bf.PathModel)``. A type has no Python help text of its own, so this is how
    to read its docstring; a function's also shows with ``help()``.

    Raises
    ------
    TypeError
        If ``obj`` did not come from Julia, such as ``bf.mcm.Particles``.
    """
    import juliacall

    if isinstance(obj, _Guest):
        julia_obj = obj._modules()[0]
    elif hasattr(obj, "_julia"):
        julia_obj = obj._julia
    elif isinstance(obj, juliacall.ValueBase):
        julia_obj = obj
    else:
        raise TypeError(f"bf.doc: {obj!r} did not come from Julia; use help() for a "
                        "Python object")
    print(_julia_doc(julia_obj))


def forwarded_names() -> list:
    """Return the Python spellings of the forwarded Bifrost names; empty before start."""
    return dir(_bifrost)
