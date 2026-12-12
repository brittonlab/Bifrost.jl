# Locates the uv-managed Python interpreter that carries pypolar, for
# test_compare_pypolar.jl. Deliberately independent of PythonCall: PythonCall reads
# `JULIA_PYTHONCALL_EXE` once, when it first loads, so this must run before
# `import PythonCall` and must be testable without it.

"""
    pypolar_python(root) -> String

Path of the interpreter in the uv-managed `.venv` under repository root `root`
(`.venv/bin/python`, or `.venv/Scripts/python.exe` on Windows). Throws if it does not
exist; it never falls back to whatever `python` is on `PATH`.
"""
function pypolar_python(root::AbstractString)
    py = Sys.iswindows() ? joinpath(root, ".venv", "Scripts", "python.exe") :
         joinpath(root, ".venv", "bin", "python")
    isfile(py) || error(
        "pypolar interpreter not found at $py. The comparison tests need the uv-managed " *
        "Python environment; run `uv sync` in the repository root ($root) " *
        "(README step 4). A git worktree needs its own `uv sync`.",
    )
    return py
end

"""
    configure_pypolar_env!(root, env = ENV) -> String

Point PythonCall at the project venv interpreter by setting `JULIA_PYTHONCALL_EXE` in
`env`, and select the Null CondaPkg backend. Throws if `JULIA_PYTHONCALL_EXE` is already
set to a different interpreter. Call before `import PythonCall`.
"""
function configure_pypolar_env!(root::AbstractString, env = ENV)
    py = pypolar_python(root)
    preset = get(env, "JULIA_PYTHONCALL_EXE", nothing)
    if preset !== nothing && normpath(preset) != normpath(py)
        error(
            "JULIA_PYTHONCALL_EXE is already set to $preset, but the comparison tests " *
            "need the project venv interpreter $py. Unset JULIA_PYTHONCALL_EXE (or set " *
            "it to $py) and rerun.",
        )
    end
    env["JULIA_PYTHONCALL_EXE"] = py
    get!(env, "JULIA_CONDAPKG_BACKEND", "Null")
    return py
end
