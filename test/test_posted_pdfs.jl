using Test

# T-GUARDRAIL
#
# publications/tools/check-posted-pdfs.py checks every link of each posted PDF: a link
# into a folder a publish rewrites against the manual about to be pushed, which can stop
# the publish, and every other link over the network before deployment. These tests run its
# pure functions with python3 on fixed records, addresses and answers, and make no request.
# They pin how a record is read, where a link is sent, how an answer is judged, and which
# links each stage checks.

const _pp_PUBLICATIONS = joinpath(dirname(@__DIR__), "publications")
const _pp_TOOL = joinpath(_pp_PUBLICATIONS, "tools", "check-posted-pdfs.py")
const _pp_SITE = "https://brittonlab.github.io/Bifrost.jl-docs"

# The address of `rest` on the manual's site.
_pp_at(rest) = string(_pp_SITE, '/', rest)

# MANUAL_RELEASE_TAG, the rule by which the docs build tells a release tag.
include(joinpath(dirname(@__DIR__), "docs", "manual-version.jl"))

# Runs `code` with the tool loaded as `pp`; the return value is what it prints, by line.
function _pp_python(code, args...)
    prelude = """
        import importlib.util, sys
        spec = importlib.util.spec_from_file_location("pp", sys.argv[1])
        pp = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(pp)
        """
    return readlines(`python3 -c $(prelude * code) $_pp_TOOL $args`)
end

# What reading the record `text` gives: each entry, or the error.
_pp_read(text) = _pp_python("""
    try:
        for e in pp.parse_record(sys.argv[2], "x/posted.toml", "x"):
            print(e.number, e.paper, e.pdf, e.tag, *e.retired)
    except pp.RecordError as error:
        print(error)
    """, text)

const _pp_ENTRY = """
    [[posted]]
    pdf = "https://arxiv.org/pdf/2612.01234v2"
    tag = "v1.0.0"
    """

@testset "a record is read, or stops naming the entry (T-GUARDRAIL)" begin
    @test _pp_read("# none yet\n") == []
    retired = _pp_at("v1.10/a/#b")
    @test _pp_read(_pp_ENTRY * """
        [[posted]]
        pdf = "file:///tmp/main.pdf"
        tag = "v1.10.3"
        retired = ["$retired"]
        """) == ["1 x https://arxiv.org/pdf/2612.01234v2 v1.0.0",
                 "2 x file:///tmp/main.pdf v1.10.3 $retired"]
    # Catches an entry whose PDF would be checked at the wrong address, or never: a field
    # missing, misspelt or malformed, an arXiv address without its version, which follows
    # each new version, and an entry recorded twice.
    entry(lines...) = "[[posted]]\n" * join(lines, "\n")
    pdf = "pdf = \"https://arxiv.org/pdf/2612.01234v2\""
    tag = "tag = \"v1.0.0\""
    not_pdf = "is not the address of a PDF on arXiv with its version, " *
              "https://arxiv.org/pdf/<id>v<n>, nor a file:// address"
    @test _pp_read(entry("pdf = \"https://arxiv.org/pdf/2612.01234\"", tag)) ==
          ["x/posted.toml: entry 1: pdf = 'https://arxiv.org/pdf/2612.01234' $not_pdf"]
    @test _pp_read(entry("pdf = \"https://example.org/main.pdf\"", tag)) ==
          ["x/posted.toml: entry 1: pdf = 'https://example.org/main.pdf' $not_pdf"]
    @test _pp_read(entry(tag)) == ["x/posted.toml: entry 1: pdf = None $not_pdf"]
    @test _pp_read(entry(pdf)) ==
          ["x/posted.toml: entry 1: tag = None is not a release tag vX.Y.Z"]
    @test _pp_read(entry(pdf, "tag = \"v1.0\"")) ==
          ["x/posted.toml: entry 1: tag = 'v1.0' is not a release tag vX.Y.Z"]
    @test _pp_read(entry(pdf, tag, "url = \"x\"")) ==
          ["x/posted.toml: entry 1: unknown key 'url'"]
    @test _pp_read(entry(pdf, tag, "retired = \"x\"")) ==
          ["x/posted.toml: entry 1: retired is not a list of addresses"]
    @test _pp_read(entry(pdf, tag, "retired = [\"x\", \"x\"]")) ==
          ["x/posted.toml: entry 1: retired names a link twice"]
    @test _pp_read(_pp_ENTRY * _pp_ENTRY) == ["x/posted.toml: entry 2: " *
                                              "https://arxiv.org/pdf/2612.01234v2 is " *
                                              "recorded twice"]
    @test _pp_read("$pdf\n$tag\n") == ["x/posted.toml: unknown key 'pdf'; an entry is " *
                                       "a [[posted]] table"]
    @test _pp_read("[posted]\n$pdf\n$tag\n") ==
          ["x/posted.toml: posted is not a list of [[posted]] tables"]
    @test startswith(only(_pp_read("[[posted]\n")), "x/posted.toml: not TOML: ")
    # Catches a paper with no record passed over, or stopping the check with a traceback.
    absent = joinpath(mktempdir(), "posted.toml")
    @test _pp_python("""
        try:
            pp.read_records(sys.argv[2:])
        except pp.RecordError as error:
            print(error)
        """, absent) == ["$absent: does not exist; every paper has a record, empty until " *
                         "a PDF of it is posted"]
end

@testset "the release tag of a record is the manual's (T-GUARDRAIL)" begin
    tags = ["v1.0.0", "v10.20.30", "v0.0.0", "v1.0", "v01.0.0", "1.0.0", "v1.0.0-rc1",
            "v1.0.0.1", "v1.0.0 "]
    python = _pp_python("""
        for tag in sys.argv[2:]:
            print("true" if pp.RELEASE_TAG.fullmatch(tag) else "false")
        """, tags...)
    # Catches a record that takes, as the release a PDF was built from, a tag the docs
    # build does not publish as a release, or refuses one it does.
    @test python == string.(contains.(tags, MANUAL_RELEASE_TAG))
    @test count(==("true"), python) == 3
end

@testset "every committed record parses, with no rehearsal entry (T-GUARDRAIL)" begin
    root = dirname(@__DIR__)
    papers = filter(readdir(_pp_PUBLICATIONS)) do name
        isfile(joinpath(_pp_PUBLICATIONS, name, "docs-pages.toml"))
    end
    @test papers ⊇ ["2026_julia_release", "demo"]
    # As git names them, with "/" on every system.
    records = readlines(`git -C $root ls-files -- 'publications/*/posted.toml'`)
    # Catches a paper whose posted PDFs no publish checks.
    @test records ⊇ [join(["publications", p, "posted.toml"], '/') for p in papers]
    # Catches a record that stops every publish, and an entry at a file:// address, which
    # the parser accepts for a rehearsal and which no reader can open.
    lines = _pp_python("""
        for record in sys.argv[2:]:
            try:
                for e in pp.read_records([record]):
                    print(e.paper, e.number, e.pdf)
            except pp.RecordError as error:
                print("malformed:", error)
        """, joinpath.(root, records)...)
    @test filter(startswith("malformed:"), lines) == []
    @test filter(contains("file://"), lines) == []
end

# Where each address goes when a publish rewrites v1.0.3 and v1.0.
const _pp_SORTED = [
    _pp_at("v1.0/api/fiber-path/#Bifrost.X") => "manual v1.0",
    _pp_at("v1.0.3/index.html") => "manual v1.0.3",
    _pp_at("v1.0") => "manual v1.0",
    _pp_at("v1.0.1/api/") => "site",
    _pp_at("v1.00/") => "site",
    _pp_at("draft/numerics/#a") => "site",
    _pp_SITE => "site",
    _pp_at("") => "site",
    "https://brittonlab.github.io/Bifrost.jl-docs-old/v1.0/" => "web",
    "https://doi.org/10.1049/el:19810108" => "doi 10.1049/el:19810108",
    "http://dx.doi.org/10.1364%2FAO.18.002241" => "doi 10.1364/AO.18.002241",
    "doi:10.1000/182" => "doi 10.1000/182",
    "https://doi.org/" => "web",
    "https://arxiv.org/abs/2001.07625" => "web",
    "http://example.org/a?b=c#d" => "web",
    "mailto:someone@example.org" => "mail",
    "ftp://example.org/x" => "other",
    "file:///tmp/main.pdf" => "other",
]

_pp_sorted(paths, uris) = _pp_python("""
    paths = sys.argv[2].split()
    for uri in sys.argv[3:]:
        link = pp.sort_link(uri, paths)
        assert link.kind in pp.KINDS
        print(link.kind, link.folder or link.doi)
    """, paths, uris...) .|> rstrip

@testset "a link is sent where it can be checked (T-GUARDRAIL)" begin
    # Catches a link into a folder the publish rewrites sent to the network, which opens
    # the old manual before the push and the new one only after it, too late to stop it;
    # a link into another folder, or a look-alike, checked against the build; and a DOI
    # sent to its publisher, which may refuse a script.
    @test _pp_sorted("v1.0.3 v1.0", first.(_pp_SORTED)) == last.(_pp_SORTED)
    # Called on its own, with no folder named, the network stage opens every page of the
    # site.
    @test _pp_sorted("", [_pp_at("v1.0/api/"), _pp_at("draft/")]) == ["site", "site"]
end

@testset "an answer is judged (T-GUARDRAIL)" begin
    doi = _pp_python("""
        for status, body in [(200, '{"responseCode":1,"handle":"10.1/x"}'),
                             (404, '{"responseCode":100}'), (200, '{"responseCode":200}'),
                             (500, ''), (200, '<html></html>')]:
            print(pp.judge_doi(status, body))
        print(pp.handle_address("10.1049/el:19810108"))
        print(pp.handle_address("10.1002/(SICI)1097-0258"))
        """)
    # Catches a DOI the handle API does not hold, or an answer that is not the API's,
    # taken for a registered one, and a DOI requested at an address that is not its own.
    @test doi == ["None", "not registered at doi.org",
                  "doi.org answered with response code 200", "doi.org answered status 500",
                  "doi.org answered with no JSON",
                  "https://doi.org/api/handles/10.1049/el%3A19810108",
                  "https://doi.org/api/handles/10.1002/%28SICI%291097-0258"]
    # Catches an address answering an error taken for one that opens.
    @test _pp_python("""
        for status in (200, 204, 403, 404, 500):
            print(pp.judge_web(status))
        """) == ["None", "None", "status 403", "status 404", "status 500"]
    # Catches a link whose anchor is gone, or whose page did not open, passed as good: the
    # judgment check-pdf-links.py and both stages share.
    @test _pp_python("""
        judge = pp.pdf_links.judge_anchor
        for uri in ("p#a", "p#b%20c", "p#c", "p"):
            print(judge(uri, {"a", "b c"}))
        print(judge("p#a", ValueError("status 404")))
        """) == ["None", "None", "no element with that id", "None", "status 404"]
end

@testset "each stage checks its own links, and a retired one in neither (T-GUARDRAIL)" begin
    retired = _pp_at("v1.0/a/#gone-on-purpose")
    found = [_pp_at("v1.0/a/#x"), _pp_at("v1.0/a/#gone"), retired, _pp_at("draft/b/"),
             "https://doi.org/10.1/x", "https://example.org/", "mailto:someone@example.org",
             "ftp://example.org/x"]
    # A link fails when its address holds "gone" or is the ftp one; every page links each.
    checked(stage, retire...) = _pp_python("""
        entry = pp.Posted("x/posted.toml", 2, "x", "file:///main.pdf", "v1.0.0",
                          tuple(sys.argv[4:]))
        found = {uri: [3] for uri in sys.argv[3].split()}
        opened = lambda link: (f"failed, {link.kind}"
                               if "gone" in link.uri or link.kind == "other" else None)
        problems, tally = pp.check(entry, found, ["v1.0"], sys.argv[2], opened)
        print(*problems, sep="\\n")
        print(*sorted(tally.items()))
        """, stage, join(found, " "), retire...)
    # Catches a link checked by both stages, or by neither; a retired link that still
    # stops a publish; and a retired address that names no link of the PDF, an override
    # wider than what it names, accepted silently.
    @test checked("manual", retired, _pp_at("v1.0/a/#typo")) == [
        "$_pp_SITE/v1.0/a/#typo: retired in entry 2 of x/posted.toml, but not a link " *
        "of the PDF",
        "page 3: $_pp_SITE/v1.0/a/#gone: failed, manual",
        "('elsewhere', 4) ('mail', 1) ('manual', 2) ('manual failed', 1) ('retired', 1)"]
    @test checked("network") == [
        "page 3: ftp://example.org/x: failed, other",
        "('doi', 1) ('elsewhere', 3) ('mail', 1) ('other', 1) ('other failed', 1) " *
        "('site', 1) ('web', 1)"]
end
