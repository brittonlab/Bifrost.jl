# Blocks on one page can share a sandbox. Replay their displayed results as a unit,
# leaving links, citations, and the surrounding Markdown to Documenter.
module ExampleCache

using Documenter
using Documenter: Builder, Expanders, Selectors, Node, MultiOutput, MultiCodeBlock,
                  MultiOutputElement, SetupNode
using Documenter.MarkdownAST: CodeBlock
using SHA: sha256
using TOML
using ..BuildCache: ROOT, STORE, DOCS, HEADLESS, SOLVE, CROSS, FIBER, ALL, RECIPES,
                    snapshot, progress, reason, save

const REUSE = Ref(true)
const PENDING = Function[]
const FIRST_BLOCK = IdDict{Node,String}()

function layers(page)
    if page == "how-to/compute-nonlinear-scattering.md"
        return [FIBER; "src/nonlinear"; RECIPES]
    elseif page == "how-to/plot-a-fiber-and-a-result.md"
        return [SOLVE; "ext"]
    elseif page == "materials-and-waveguide.md"
        return CROSS
    elseif page == "how-to/choose-materials-and-a-cross-section.md"
        return [CROSS; RECIPES]
    elseif page in ("how-to/build-a-path.md", "how-to/compute-polarization-observables.md",
                    "how-to/make-inputs-uncertain.md", "tutorials/basic-usage.md")
        return [SOLVE; RECIPES]
    elseif page in ("birefringence-mechanisms.md", "developing.md", "numerics.md",
                    "observables.md", "propagation-equation.md", "api/polarization-math.md",
                    "how-to/run-on-many-threads.md", "how-to/solve-to-a-stated-accuracy.md",
                    "reference/regime-of-operation.md")
        return SOLVE
    end
    return ALL
end

# The payload contains only text, including the MIME strings Documenter generates
# for figures. No Julia objects or executable code are deserialized.
encode(x::CodeBlock) = Dict("language" => x.info, "text" => x.code)
encode(x::MultiOutputElement) =
    Dict("display" => Dict(string(k) => v for (k, v) in x.element))

function decode(child)
    haskey(child, "text") && return CodeBlock(child["language"], child["text"])
    return MultiOutputElement(Dict{MIME,Any}(MIME(k) => v for (k, v) in child["display"]))
end

function restore!(node, children)
    block = node.element
    node.element = if startswith(block.info, "@example")
        MultiOutput(block)
    elseif startswith(block.info, "@repl")
        MultiCodeBlock(block, "julia-repl", [])
    else
        SetupNode(block.info, block.code)
    end
    for child in children
        push!(node.children, Node(decode(child)))
    end
end

function prepare(page, nodes)
    name = joinpath("docs-examples", page)
    file = joinpath(STORE, name * ".toml")
    payload = joinpath(STORE, name * ".results.toml")
    outputs = [relpath(payload, ROOT)]
    code = [(node.element.info, node.element.code) for node in nodes]
    inputs = snapshot(layers(page), [DOCS; HEADLESS; "docs/example-cache.jl"])
    inputs["blocks"] = bytes2hex(sha256(repr(code)))
    inputs["threads"] = string(Threads.nthreads())
    why = REUSE[] ? reason(ROOT, file, inputs, outputs) : "forced"
    if isnothing(why)
        blocks = TOML.parsefile(payload)["blocks"]
        for i in eachindex(blocks, nodes)
            restore!(nodes[i], blocks[i]["children"])
        end
        progress("$name cached")
        return
    end
    FIRST_BLOCK[first(nodes)] = "$name running ($why)"
    push!(PENDING, function ()
        blocks = [Dict("children" => [encode(c.element) for c in node.children])
                  for node in nodes]
        mkpath(dirname(payload))
        open(io -> TOML.print(io, Dict("blocks" => blocks)), payload, "w")
        save(ROOT, file, inputs, outputs)
    end)
end

abstract type ReportExamples <: Expanders.ExpanderPipeline end
Selectors.order(::Type{ReportExamples}) = 0.5
Selectors.strict(::Type{ReportExamples}) = false
Selectors.matcher(::Type{ReportExamples}, node, page, doc) = haskey(FIRST_BLOCK, node)
Selectors.runner(::Type{ReportExamples}, node, page, doc) =
    progress(pop!(FIRST_BLOCK, node))

# A nested block can share a sandbox with a top-level block. Leave the whole page to
# Documenter when its execution depends on nesting or page metadata.
function nested_code(node)
    return any(child -> child.element isa CodeBlock || nested_code(child), node.children)
end

# After parsing and before ExpandTemplates, the original code blocks are intact.
abstract type ReadExamples <: Builder.DocumentPipeline end
Selectors.order(::Type{ReadExamples}) = 1.9

function Selectors.runner(::Type{ReadExamples}, doc::Documenter.Document)
    for (name, page) in sort!(collect(doc.blueprint.pages); by = first)
        any(nested_code, page.mdast.children) && continue
        nodes = [node for node in page.mdast.children if node.element isa CodeBlock]
        any(n -> occursin(r"^@(eval|meta)\b", n.element.info), nodes) && continue
        filter!(n -> occursin(r"^@(example|setup|repl)\b", n.element.info), nodes)
        isempty(nodes) || prepare(name, nodes)
    end
end

function finish()
    isempty(FIRST_BLOCK) || error("Documenter missed a cached example page")
    foreach(f -> f(), PENDING)
    empty!(PENDING)
end

end
