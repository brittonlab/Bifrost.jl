# The Python → Julia half of the Python guest boundary (`src/bifrost_py`): conversion
# rules for Python values crossing into any Bifrost call. `bifrost_py.start()` registers
# them with juliacall's PythonCall. Bifrost does not load PythonCall itself, because
# loading it starts a Python interpreter. The Julia → Python half is
# `src/python-boundary.jl`.

# Python callables a user passes as a profile: functions and lambdas, builtins
# (`math.sin`), bound methods, NumPy ufuncs (`np.sin`), and `functools.partial`.
const _PYTHON_CALLABLES = ("builtins:function", "builtins:builtin_function_or_method",
                           "builtins:method", "numpy:ufunc", "functools:partial")

# Register Bifrost's Python → Julia conversion rules with `PC`, juliacall's PythonCall,
# once per process:
#
# - a `bifrost_py.mcm.Particles` becomes a `Particles` holding its samples in order;
# - a `types.SimpleNamespace` becomes a `NamedTuple` with the same fields in the same
#   order, each value converted by these rules;
# - a list of real numbers becomes a `Vector{Float64}`, and a list of equal-length lists
#   of real numbers a `Matrix{Float64}` with one row per inner list, as numpy reads it;
#   any other list converts as PythonCall converts it by default;
# - a Python callable becomes a Julia function whose return value converts by these
#   rules.
function _register_python_rules(PC::Module)
    canonical = PC.PYCONVERT_PRIORITY_CANONICAL
    convert_any(x) = PC.pyconvert(Any, x)
    PC.pyconvert_add_rule("bifrost_py._mcm:Particles", Particles,
        (T, x) -> PC.pyconvert_return(Particles(PC.pyconvert(Vector{Float64}, x.particles))),
        canonical)
    function namespace(T, x)
        fields = PC.pybuiltins.vars(x)
        names = Tuple(Symbol(PC.pyconvert(String, k)) for k in fields)
        return PC.pyconvert_return(NamedTuple{names}(Tuple(convert_any(fields[k])
                                                           for k in fields)))
    end
    PC.pyconvert_add_rule("types:SimpleNamespace", NamedTuple, namespace, canonical)
    is_real(e) = (PC.pyisinstance(e, PC.pybuiltins.float) ||
                  PC.pyisinstance(e, PC.pybuiltins.int)) &&
                 !PC.pyisinstance(e, PC.pybuiltins.bool)
    function real_list(T, x)
        (isempty(x) || !all(is_real, x)) && return PC.pyconvert_unconverted()
        return PC.pyconvert_return(Float64[PC.pyconvert(Float64, e) for e in x])
    end
    PC.pyconvert_add_rule("builtins:list", Vector{Float64}, real_list, canonical)
    is_list(e) = PC.pyisinstance(e, PC.pybuiltins.list)
    function real_matrix(T, x)
        (isempty(x) || !all(is_list, x)) && return PC.pyconvert_unconverted()
        rows = [Float64[PC.pyconvert(Float64, e) for e in row]
                for row in x if !isempty(row) && all(is_real, row)]
        length(rows) == length(x) && allequal(length, rows) ||
            return PC.pyconvert_unconverted()
        return PC.pyconvert_return([rows[i][j] for i in eachindex(rows),
                                                   j in eachindex(first(rows))])
    end
    PC.pyconvert_add_rule("builtins:list", Matrix{Float64}, real_matrix, canonical)
    for t in _PYTHON_CALLABLES
        PC.pyconvert_add_rule(t, Function,
            (T, f) -> PC.pyconvert_return((args...) -> convert_any(f(args...))), canonical)
    end
    return nothing
end
