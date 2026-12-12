# Sends GR's figures to its null workstation, type 100, so that no figure opens a window,
# whatever the shell exports. A notebook includes this file before it loads Plots. A file
# export, `savefig` or `show` as SVG, opens a workstation of its own and still writes.
ENV["GKSwstype"] = "100"
# GR's library takes GKS_WSTYPE over GKSwstype, and with GRDISPLAY set to "plot" GR starts
# its viewer.
delete!(ENV, "GKS_WSTYPE")
delete!(ENV, "GRDISPLAY")
nothing
