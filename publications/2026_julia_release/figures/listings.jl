# The code listings of Sec. software: runs each file of paper/listings, which the paper
# typesets as it stands, and checks the numbers its caption quotes.
#
#     pub=publications/2026_julia_release
#     julia --project="$pub" "$pub/figures/listings.jl"
using Printf, Statistics

const LISTINGS_DIR = joinpath(@__DIR__, "..", "paper", "listings")

# Each listing runs in a module of its own, as it would in a fresh session.
function run_listing(name)
    listing = Module(Symbol(name))
    Base.include(listing, joinpath(LISTINGS_DIR, name * ".jl"))
    return listing
end

# Stop unless `value` printed to one decimal is the caption's `quoted`.
function check_caption(label, quantity, value, quoted)
    printed = @sprintf("%.1f", value)
    @printf("Listing %s: %s %s (caption: %s)\n", label, quantity, printed, quoted)
    printed == quoted ||
        error("Listing $label: $quantity is $printed, but the caption quotes $quoted")
end

# Listing lst:author, a routed, spun fiber: "The resulting DGD is 8.6 fs."
author = run_listing("author")
check_caption("lst:author", "DGD (fs)", author.dgd * 1e15, "8.6")

# Listing lst:mcm, a fiber at an uncertain temperature: "about 106.6 ± 0.7 fs".
mcm = run_listing("uncertain-temperature")
dgd_samples_fs = mcm.dgd.particles .* 1e15
check_caption("lst:mcm", "mean DGD (fs)", mean(dgd_samples_fs), "106.6")
check_caption("lst:mcm", "DGD standard deviation (fs)", std(dgd_samples_fs), "0.7")
