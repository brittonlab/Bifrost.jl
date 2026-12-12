# The label of a test's entry on a paper's Tests page, which a `\srctest[fragment]{file.jl}`
# mark of the paper links to. publications/tools/link-anchors.py resolves the mark with
# the same rule, its `test_label`; test/test_link_anchors.jl fails when the two differ.
# Loads no package, so that the test includes this file.

# The fragment in lowercase, each run of characters other than a-z and 0-9 one "-",
# trimmed of "-".
_slug(fragment) = strip(replace(lowercase(fragment), r"[^a-z0-9]+" => "-"), '-')

_test_label(paper, file, fragment) =
    string(paper, "-test-", first(splitext(file)), "-", _slug(fragment))
