using Test

include(joinpath(@__DIR__, "pypolar_python.jl"))

# T-GUARDRAIL
#
# The pypolar interpreter resolver fails loudly and actionably instead of letting
# PythonCall fall back to a `python` on PATH that lacks pypolar. Runs against a
# temporary directory and a Dict standing in for ENV, so it does not depend on PythonCall
# (which reads `JULIA_PYTHONCALL_EXE` only once, at first load).
@testset "pypolar_python resolver (T-GUARDRAIL)" begin
    stub_layout(root) =
        Sys.iswindows() ? joinpath(root, ".venv", "Scripts", "python.exe") :
        joinpath(root, ".venv", "bin", "python")
    function make_stub(root)
        py = stub_layout(root)
        mkpath(dirname(py))
        touch(py)
        return py
    end
    caught(f) =
        try
            f()
            nothing
        catch err
            err
        end

    @testset "missing .venv throws and says to run uv sync" begin
        mktempdir() do root
            e = caught(() -> pypolar_python(root))
            @test e isa ErrorException
            @test occursin("uv sync", e.msg)
            @test occursin(stub_layout(root), e.msg)
        end
    end

    @testset "stub interpreter in platform layout is returned" begin
        mktempdir() do root
            py = make_stub(root)
            @test pypolar_python(root) == py
        end
    end

    @testset "configure sets JULIA_PYTHONCALL_EXE and the Null backend" begin
        mktempdir() do root
            py = make_stub(root)
            env = Dict{String,String}()
            @test configure_pypolar_env!(root, env) == py
            @test env["JULIA_PYTHONCALL_EXE"] == py
            @test env["JULIA_CONDAPKG_BACKEND"] == "Null"
        end
    end

    @testset "configure accepts a pre-set identical interpreter" begin
        mktempdir() do root
            py = make_stub(root)
            env = Dict("JULIA_PYTHONCALL_EXE" => py)
            @test configure_pypolar_env!(root, env) == py
        end
    end

    @testset "configure refuses a conflicting JULIA_PYTHONCALL_EXE, naming both" begin
        mktempdir() do root
            py = make_stub(root)
            other = joinpath(root, "elsewhere", "python")
            env = Dict("JULIA_PYTHONCALL_EXE" => other)
            e = caught(() -> configure_pypolar_env!(root, env))
            @test e isa ErrorException
            @test occursin(other, e.msg)
            @test occursin(py, e.msg)
            @test env["JULIA_PYTHONCALL_EXE"] == other
        end
    end
end
