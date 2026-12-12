# Run a Pluto notebook headless and write its static HTML render.
#
#     julia --project=test/human tools/pluto_export.jl NOTEBOOK.jl [OUT.html]
#
# Any environment with Pluto works; the notebook activates its own.
# OUT.html defaults to NOTEBOOK's basename in `tempdir()`; the render is generated output
# and is never committed. Exits nonzero, naming each failing cell, if any cell errors.
# The notebook file itself is left untouched.

import Pluto

length(ARGS) in (1, 2) ||
    error("usage: julia --project=test/human tools/pluto_export.jl " *
          "NOTEBOOK.jl [OUT.html]")
notebook_path = abspath(ARGS[1])
html_path = length(ARGS) == 2 ? abspath(ARGS[2]) :
            joinpath(tempdir(), splitext(basename(notebook_path))[1] * ".html")

session = Pluto.ServerSession()
session.options.server.disable_writing_notebook_files = true
notebook = Pluto.SessionActions.open(session, notebook_path; run_async = false)
write(html_path, Pluto.generate_html(notebook))
failed = filter(cell -> cell.errored, notebook.cells)
for cell in failed
    println(stderr, "cell ", cell.cell_id, " errored:\n", first(split(cell.code, '\n')),
            "\n", get(cell.output.body, :msg, cell.output.body))
end
Pluto.SessionActions.shutdown(session, notebook)
println("wrote ", html_path)
exit(isempty(failed) ? 0 : 1)
