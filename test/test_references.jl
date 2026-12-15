using Test
using TOML
using Unicode

# T-GUARDRAIL: src/utils/refs.bib is the one registry of the works Bifrost cites. A
# citation is the token `bibkey:<key>`, raw in a comment and `[bibkey:<key>](@cite)` in a
# docstring or a manual page, so one search finds every use of a work. Every token names an
# entry, every key has the agreed form, and a DOI appears only in the registry, apart from
# the citation notices for Bifrost itself and the exceptions allowlisted below.

const _REFS_ROOT = dirname(@__DIR__)
const _REFS_BIB = joinpath("src", "utils", "refs.bib")
const _REFS_ABBREVIATIONS = joinpath("src", "utils", "refs_abbreviation.toml")

# A key: the first author's last name, the year, and a letter, in lowercase ASCII.
const _REFS_KEY_FORM = r"^([a-z]+)([0-9]{4})([a-z])$"
# A citation. The prefix alone, as in "the `bibkey:` prefix", names no work.
const _REFS_TOKEN = r"bibkey:([A-Za-z0-9_]+)"
# A DOI, by the Crossref pattern for modern DOIs.
const _REFS_DOI = r"\b10\.\d{4,9}/[-._;()/:A-Za-z0-9]+"

# Paths that may hold a DOI, each with its reason. A path ending in "/" covers a directory.
const _REFS_NOTEBOOK = "a notebook rendered outside the manual"
const _REFS_DOI_ALLOWLIST = Dict(
    _REFS_BIB => "the registry itself",
    "test/human/test_nonlinear.jl" => _REFS_NOTEBOOK,
    "docs/physics-demos.jl" => _REFS_NOTEBOOK,
    "test/test_posted_pdfs.jl" => "links a posted PDF may hold, the fixtures of its check",
)
# Classes of file that may hold a DOI: Python, which the registry does not cover, and binary
# files such as PDFs, which cannot carry a token.
_refs_is_python(path) = endswith(path, ".py")
_refs_is_binary(bytes) = 0x00 in bytes || !isvalid(String, bytes)

_refs_allowlisted(path) = any(keys(_REFS_DOI_ALLOWLIST)) do entry
    endswith(entry, "/") ? startswith(path, entry) : path == entry
end

const _REFS_FILES = readlines(`git -C $_REFS_ROOT ls-files`)

# Each kind of work: its BibTeX entry type, the fields its entry may hold besides `kind`,
# and the fields it must hold, where a group of alternatives needs any one of them. The
# sets are those of the bifrost-docs skill, "Adding a work to the registry"; every other
# field, such as an abstract or keywords, is refused.
const _REFS_KINDS = Dict(
    "paper" => (type = "article",
        allowed = ["author", "title", "journal", "volume", "number", "pages", "year",
                   "doi", "issn", "eprint", "archiveprefix"],
        required = [["author"], ["title"], ["journal"], ["year"]]),
    "conference paper" => (type = "inproceedings",
        allowed = ["author", "title", "booktitle", "pages", "publisher", "year", "doi",
                   "issn"],
        required = [["author"], ["title"], ["booktitle"], ["year"]]),
    "preprint" => (type = "misc",
        allowed = ["author", "title", "year", "eprint", "archiveprefix", "primaryclass",
                   "doi"],
        required = [["author"], ["title"], ["year"], ["eprint"], ["archiveprefix"]]),
    "book" => (type = "book",
        allowed = ["author", "editor", "title", "edition", "publisher", "year", "isbn",
                   "doi"],
        required = [["author", "editor"], ["title"], ["year"]]),
    "thesis" => (type = "phdthesis",
        allowed = ["author", "title", "school", "year", "url"],
        required = [["author"], ["title"], ["school"], ["year"]]),
    "report" => (type = "techreport",
        allowed = ["author", "title", "institution", "number", "year", "url"],
        required = [["author"], ["title"], ["institution"], ["year"]]),
    "software" => (type = "misc",
        allowed = ["author", "title", "version", "year", "url", "doi"],
        required = [["author"], ["title"], ["year"], ["url", "doi"]]),
    "website" => (type = "misc",
        allowed = ["author", "title", "year", "url", "urldate"],
        required = [["author"], ["title"], ["year"], ["url"]]),
    "media" => (type = "misc",
        allowed = ["author", "title", "year", "howpublished", "url"],
        required = [["author"], ["title"], ["year"], ["howpublished"]]),
    "conversation" => (type = "misc",
        allowed = ["author", "title", "year", "month", "howpublished"],
        required = [["author"], ["title"], ["year"], ["howpublished"]]),
)

# The `name = {value}` fields of an entry body, with whitespace in each value collapsed.
# Text the scan cannot read as fields is returned as the second value.
function _refs_fields(body)
    fields = Dict{String,String}()
    rest = body
    while (m = match(r"^\s*(\w+)\s*=\s*\{", rest)) !== nothing
        start = ncodeunits(m.match) + 1
        depth, i = 1, start
        while depth > 0
            depth += rest[i] == '{' ? 1 : rest[i] == '}' ? -1 : 0
            i = nextind(rest, i)
        end
        fields[lowercase(m.captures[1])] =
            replace(rest[start:prevind(rest, i, 2)], r"\s+" => " ")
        rest = replace(rest[i:end], r"^\s*,"s => "")
    end
    return fields, strip(rest)
end

# Each registry entry as `key => (type, fields)`, with the key's `bibkey:` prefix removed,
# and every key as written.
function _refs_entries()
    text = read(joinpath(_REFS_ROOT, _REFS_BIB), String)
    entries = Dict{String,Tuple{String,Dict{String,String}}}()
    raw_keys = String[]
    for m in eachmatch(r"@(\w+)\{([^,\s]+),(.*?)\n\}"s, text)
        push!(raw_keys, m.captures[2])
        fields, unread = _refs_fields(m.captures[3])
        isempty(unread) || error("refs.bib: entry $(m.captures[2]) has unreadable text " *
                                 repr(unread))
        entries[replace(m.captures[2], r"^bibkey:" => "")] =
            (lowercase(m.captures[1]), fields)
    end
    return entries, raw_keys
end

# Letters left without an ASCII base when their marks are stripped, as a key spells them.
const _REFS_KEY_LETTERS = Dict('ı' => "i", 'ø' => "o", 'ł' => "l", 'ß' => "ss",
                               'æ' => "ae", 'œ' => "oe")

# The first author's last name, folded to lowercase ASCII letters: marks are stripped, a
# letter in `_REFS_KEY_LETTERS` is spelled out, and spaces, hyphens and apostrophes go. A
# braced author is an organization, named by its first word. Any other letter is an error,
# so a key never drops a letter silently.
function _refs_first_author_key(author)
    first_author = strip(split(author, " and ")[1])
    name = if startswith(first_author, "{")
        split(strip(first_author, ['{', '}']))[1]
    elseif occursin(',', first_author)
        split(first_author, ',')[1]
    else
        split(first_author)[end]
    end
    folded = lowercase(Unicode.normalize(name; stripmark = true))
    spelled = join(get(_REFS_KEY_LETTERS, c, string(c)) for c in folded)
    unknown = filter(c -> isletter(c) && !isascii(c), spelled)
    isempty(unknown) || error("references: no ASCII spelling for $(repr(unknown)) in the " *
                              "first author $(repr(first_author)); add it to " *
                              "_REFS_KEY_LETTERS")
    return replace(spelled, r"[^a-z]" => "")
end

@testset "references: every key has the agreed form (T-GUARDRAIL)" begin
    entries, raw_keys = _refs_entries()
    # The checks below pass vacuously if the parser finds nothing.
    @test length(entries) >= 40
    @test length(raw_keys) == length(entries)
    @test all(startswith("bibkey:"), raw_keys)

    groups = Dict{Tuple{String,String},Vector{Char}}()
    for (key, (_, fields)) in entries
        m = match(_REFS_KEY_FORM, key)
        @test m !== nothing
        m === nothing && (@info "references: malformed key `$key`"; continue)
        name, year, letter = m.captures
        @test year == get(fields, "year", "")
        # A book may name only its editors.
        first_name = get(fields, "author", get(fields, "editor", ""))
        @test name == _refs_first_author_key(first_name)
        push!(get!(groups, (name, year), Char[]), only(letter))
    end
    # The letters of one first author and year run a, b, c, … without a gap.
    for (group, letters) in groups
        @test sort(letters) == collect('a':('a' + length(letters) - 1))
    end
end

@testset "references: every entry holds the fields of its kind (T-GUARDRAIL)" begin
    entries, _ = _refs_entries()
    for (key, (type, fields)) in sort!(collect(entries); by = first)
        kind = get(fields, "kind", "")
        @test haskey(_REFS_KINDS, kind)
        haskey(_REFS_KINDS, kind) || (@info "references: $key has kind `$kind`"; continue)
        spec = _REFS_KINDS[kind]
        @test type == spec.type
        type == spec.type ||
            @info "references: $key is a $kind, written @$(spec.type), not @$type"
        stray = setdiff(keys(fields), spec.allowed, ["kind"])
        isempty(stray) || @info "references: $key, a $kind, holds $(sort!(collect(stray)))"
        @test isempty(stray)
        missing_fields = [group for group in spec.required if !any(in(keys(fields)), group)]
        isempty(missing_fields) ||
            @info "references: $key, a $kind, lacks $(join.(missing_fields, " or "))"
        @test isempty(missing_fields)
    end
end

@testset "references: every journal has one abbreviation (T-GUARDRAIL)" begin
    entries, _ = _refs_entries()
    journals = Set(fields["journal"] for (_, fields) in values(entries)
                   if haskey(fields, "journal"))
    abbreviations = TOML.parsefile(joinpath(_REFS_ROOT, _REFS_ABBREVIATIONS))["journals"]
    # The checks below pass vacuously if the parser finds no journal.
    @test length(journals) >= 40
    unabbreviated = sort!(collect(setdiff(journals, keys(abbreviations))))
    for journal in unabbreviated
        @info "references: journal $(repr(journal)) has no entry in $_REFS_ABBREVIATIONS"
    end
    @test isempty(unabbreviated)
    # An abbreviation no entry uses is removed, not kept.
    unused = sort!(collect(setdiff(keys(abbreviations), journals)))
    for journal in unused
        @info "references: $_REFS_ABBREVIATIONS abbreviates $(repr(journal)), which no " *
              "entry names"
    end
    @test isempty(unused)
    # Guard: a journal is named in full in the registry, so no word of it ends in a period.
    abbreviated = sort!(filter(j -> occursin(r"\w\.(\s|$)", j), collect(journals)))
    for journal in abbreviated
        @info "references: journal $(repr(journal)) is abbreviated; write it in full"
    end
    @test isempty(abbreviated)
end

@testset "references: every token names a registry entry (T-GUARDRAIL)" begin
    entries, _ = _refs_entries()
    unknown = Tuple{String,Int,String}[]
    ntokens = 0
    for path in _REFS_FILES
        bytes = read(joinpath(_REFS_ROOT, path))
        _refs_is_binary(bytes) && continue
        for (n, line) in enumerate(eachline(IOBuffer(bytes)))
            for m in eachmatch(_REFS_TOKEN, line)
                ntokens += 1
                haskey(entries, m.captures[1]) || push!(unknown, (path, n, m.captures[1]))
            end
        end
    end
    # The scan would pass vacuously if it read no file.
    @test ntokens >= 100
    for (path, n, key) in unknown
        @info "references: `bibkey:$key` at $path:$n names no entry in $_REFS_BIB"
    end
    @test isempty(unknown)
end

@testset "references: DOIs come from the registry (T-GUARDRAIL)" begin
    entries, _ = _refs_entries()
    doi = entries["banner2026b"][2]["doi"]
    # The repository's two citation notices must reproduce the registered software DOI.
    cff_field = "doi: $doi"
    readme_link = "[doi:$doi](https://doi.org/$doi)"
    @test cff_field in readlines(joinpath(_REFS_ROOT, "CITATION.cff"))
    readme_badge = "[![Software DOI](https://zenodo.org/badge/DOI/$doi.svg)]" *
                   "(https://doi.org/$doi)"
    readme = read(joinpath(_REFS_ROOT, "README.md"), String)
    @test occursin(readme_link, readme)
    @test occursin(readme_badge, readme)
    stray = Tuple{String,Int,String}[]
    for path in _REFS_FILES
        (_refs_allowlisted(path) || _refs_is_python(path)) && continue
        bytes = read(joinpath(_REFS_ROOT, path))
        _refs_is_binary(bytes) && continue
        for (n, line) in enumerate(eachline(IOBuffer(bytes)))
            path == "CITATION.cff" && line == cff_field && continue
            if path == "README.md"
                line = replace(line, readme_link => "", readme_badge => "")
            end
            for m in eachmatch(_REFS_DOI, line)
                push!(stray, (path, n, m.match))
            end
        end
    end
    for (path, n, doi) in stray
        @info "references: DOI $doi at $path:$n; cite its `bibkey:` token instead"
    end
    @test isempty(stray)

    # A file exception whose DOIs are gone is removed from the allowlist, not kept.
    for entry in keys(_REFS_DOI_ALLOWLIST)
        endswith(entry, "/") && continue
        @test occursin(_REFS_DOI, read(joinpath(_REFS_ROOT, entry), String))
    end
end
