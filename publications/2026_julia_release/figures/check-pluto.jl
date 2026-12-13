# Opens each figure notebook in Pluto, with no browser, as a reader would: runs it, re-runs
# its setup cell, then re-runs its first code cell, as after a change of parameter. Prints
# the cells that errored after each step and stops with an error if any did. A notebook
# writes its figures whenever it runs, into paper/figures.
#
#     pub=publications/2026_julia_release
#     julia --project="$pub" "$pub/figures/check-pluto.jl" [notebook.jl ...]
#
# With no notebook named, it checks every notebook in figures/.
import Pluto

const PLUTO_HEADER = "### A Pluto.jl notebook ###"

notebook_paths = abspath.(ARGS)
if isempty(notebook_paths)
    for path in readdir(@__DIR__; join = true)
        if endswith(path, ".jl") && startswith(read(path, String), PLUTO_HEADER)
            push!(notebook_paths, path)
        end
    end
end

failures = String[]
for path in notebook_paths
    name = basename(path)
    session = Pluto.ServerSession()
    # Leave the notebook file as it is.
    session.options.server.disable_writing_notebook_files = true
    notebook = Pluto.SessionActions.open(session, path; run_async = false)
    # Each notebook shows its setup cell last, and its parameters in its first code cell.
    setup_cell = notebook.cells[end]
    occursin("Pkg.activate", setup_cell.code) ||
        error("$name: the last cell activates no environment, so it is not the setup cell")
    parameter_cell = first(cell for cell in notebook.cells
                           if !startswith(cell.code, "md\""))
    for (step, cells) in [("run", []), ("setup re-run", [setup_cell]),
                          ("parameter re-run", [parameter_cell])]
        isempty(cells) || Pluto.update_run!(session, notebook, cells)
        errored = [cell for cell in notebook.cells if cell.errored]
        println(name, ", ", step, ": ", length(errored), " of ", length(notebook.cells),
                " cells errored")
        for cell in errored
            message = get(cell.output.body, :msg, string(cell.output.body))
            println("    ", first(split(cell.code, '\n')), " -> ",
                    first(split(message, '\n')))
        end
        isempty(errored) || push!(failures, "$name ($step)")
        flush(stdout)
    end
    Pluto.SessionActions.shutdown(session, notebook)
end
isempty(failures) || error("cells errored in: ", join(failures, ", "))
