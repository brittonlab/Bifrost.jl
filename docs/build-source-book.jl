module BuildSourceBook

using SHA

export source_anchor, source_book_paths, source_fence, source_language, write_source_book

const LANGUAGE_BY_EXTENSION = Dict(
    ".jl" => "julia",
    ".json" => "json",
    ".md" => "markdown",
    ".py" => "python",
    ".sh" => "bash",
    ".toml" => "toml",
    ".yaml" => "yaml",
    ".yml" => "yaml",
)

"""
    source_book_ignore_path(repo_root)

Return the repository source-book ignore file.
"""
function source_book_ignore_path(repo_root::AbstractString)
    return joinpath(repo_root, "docs", "build-source-book-ignore")
end

"""
    source_book_ignored_paths(repo_root, paths)

Return the paths ignored by `docs/build-source-book-ignore` using Git's `.gitignore`
matcher.
"""
function source_book_ignored_paths(
    repo_root::AbstractString,
    paths::AbstractVector{<:AbstractString},
)
    ignore_path = source_book_ignore_path(repo_root)
    isfile(ignore_path) || error("Missing source-book ignore file: $ignore_path")
    paths_input = join(paths, '\0') * "\0"
    command = `git -C $repo_root`
    command = `$command -c core.excludesFile=$ignore_path`
    command = `$command check-ignore --no-index --stdin -z`
    ignored_text = read(
        pipeline(ignorestatus(command); stdin = IOBuffer(paths_input)),
        String,
    )
    return Set(split(ignored_text, '\0'; keepempty = false))
end

"""
    source_book_paths(repo_root)

Return the sorted Git-tracked paths that belong in the source book.
"""
function source_book_paths(repo_root::AbstractString)
    paths_text = read(`git -C $repo_root ls-files -z`, String)
    paths = split(paths_text, '\0'; keepempty = false)
    ignored_paths = source_book_ignored_paths(repo_root, paths)
    filter!(path -> path ∉ ignored_paths, paths)
    return sort!(paths; by = path -> path == "README.md" ? (0, path) : (1, path))
end

"""
    source_language(path)

Return the Markdown fenced-code language for `path`, or `text` when unknown.
"""
function source_language(path::AbstractString)
    return get(LANGUAGE_BY_EXTENSION, lowercase(splitext(path)[2]), "text")
end

"""
    source_book_content(content)

Return source-book content with repository URLs replaced by the literal `url`.
"""
function source_book_content(content::AbstractString)
    content = replace(content, "https://github.com" => "url")
    content = replace(content, "https://github.com" => "url")
    content = replace(content, "https://brittonlab.github.io" => "url")
    content = replace(content, "brittonlab.github.io" => "url")
    content = replace(content, "github.com" => "url")
    return content
end

"""
    source_anchor(path)

Return a stable, Markdown-safe anchor for a repository-relative `path`.
"""
function source_anchor(path::AbstractString)
    digest = bytes2hex(sha1(codeunits(path)))
    return "source-" * first(digest, 12)
end

"""
    source_fence(content)

Return a backtick fence longer than every run of backticks in `content`.
"""
function source_fence(content::AbstractString)
    longest_run = 0
    current_run = 0
    for character in content
        if character == '`'
            current_run += 1
            longest_run = max(longest_run, current_run)
        else
            current_run = 0
        end
    end
    return repeat("`", max(3, longest_run + 1))
end

"""
    source_groups(paths)

Group repository-relative paths by their top-level directory, with root files first.
"""
function source_groups(paths::AbstractVector{<:AbstractString})
    groups = Dict{String, Vector{String}}()
    for path in paths
        group = occursin('/', path) ? first(split(path, '/'; limit = 2)) : "Repository root"
        push!(get!(groups, group, String[]), path)
    end
    return sort!(collect(groups); by = first)
end

"""
    write_source_book(repo_root, output_path)

Write a monolithic Markdown source book for the selected tracked files and return their
repository-relative paths.
"""
function write_source_book(repo_root::AbstractString, output_path::AbstractString)
    paths = source_book_paths(repo_root)
    mkpath(dirname(output_path))

    open(output_path, "w") do io
        println(io, "# Bifrost Source Book")
        println(io)
        println(io, "## Table of Contents")
        println(io)
        for (group, group_paths) in source_groups(paths)
            println(io, "- $group")
            for path in group_paths
                println(io, "  - [`$path`](#$(source_anchor(path)))")
            end
        end

        println(io)
        println(io, "## Source Files")
        for path in paths
            source_path = joinpath(repo_root, path)
            content = source_book_content(read(source_path, String))
            fence = source_fence(content)
            println(io)
            println(io, "<a id=\"$(source_anchor(path))\"></a>")
            println(io)
            println(io, "### `$path`")
            println(io)
            println(io, fence * source_language(path))
            print(io, content)
            endswith(content, '\n') || println(io)
            println(io, fence)
        end
    end
    return paths
end

"""
    repository_root()

Return the root directory of the current Git repository.
"""
function repository_root()
    return readchomp(`git rev-parse --show-toplevel`)
end

function main()
    repo_root = repository_root()
    output_path = joinpath(repo_root, "docs", "build", "source-book.md")
    paths = write_source_book(repo_root, output_path)
    println("Wrote $(length(paths)) tracked files to $output_path")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end

end # module BuildSourceBook
