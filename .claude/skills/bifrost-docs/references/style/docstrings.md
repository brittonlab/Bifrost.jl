# Docstrings

The voice for a docstring in `src` or `ext`. A docstring is reference: the API pages are
drawn in part from docstrings. The rules in `../../SKILL.md` for all documentation, and for
rendered text, apply as well. `docstring-examples.md` shows four docstrings
before and after revision; read it before writing or revising one.

## Reader and voice

A docstring answers a user who is about to call the function, or who has just met its name
in the API reference: what does it do, what do I pass and in what units, what comes back,
and what can go wrong. The rest of the documentation is one link away, so a docstring does
not teach.

- **Brief, and pointing to the other pages.** A docstring is as short as its job allows.
  Explanation, a long derivation, and extended examples belong on a page under `docs/src`,
  which the docstring links to and does not restate. It links only to a page that covers
  what it documents.
- **The code's names, exactly.** An argument is called what the signature calls it.
  Programming terms such as "tuple" and "keyword" are at home here, where a page under
  `docs/src` would define or avoid them.
- **Physical terms for physical things.** A quantity is named as a physicist would name
  it: "the rotation angle on the Poincaré sphere", "the differential group delay (DGD)". A
  term the caller may not know gets a few words or a link, never a paragraph.
- **"Bifrost" acts.** Where a call does several things in order, say so as a page under
  `docs/src` would: "Bifrost (1) builds …; (2) checks …; and (3) repeats …".
- **Present tense, about the call.** The playbook's rules for docstrings hold: no history,
  and the return value is called the return value.
- **Conventions and results the caller relies on.** A convention the caller must follow,
  such as a sign or an axis, is stated in the docstring itself. A result the method rests
  on is stated with the condition under which it holds.
- **No derivations.** A docstring describes, so a derivation goes on a Theory page, and
  the docstring links to it. A derivation of a few lines that gives confidence in the
  implementation may also sit in a source comment beside the code it supports.

## Form

- **Signature line.** A docstring for a callable starts with its signature, indented four
  spaces. A function with several documented methods gives each method's docstring its own
  signature line.
- **First sentence.** One imperative sentence saying what the call does: "Describe …",
  "Set …", "Compute …".
- **Arguments in prose.** Describe arguments and options in sentences, or in a short list
  where there are several alternatives. Bifrost docstrings do not use `# Arguments`-style
  section headings.
- **Units, domains, and errors.** State the unit of each physical argument, the range it
  must lie in, and the error a caller meets outside it.
- **Backslashes.** A docstring is an ordinary string, so each backslash in its math is
  doubled: ``` ``\\sum_i`` ```.

## Internal names

A name that begins with an underscore is not part of the public API. Its docstring still
matters to the documentation of Bifrost, and it is written in the same voice and form as
any other.

- **No entry in the Reference.** An internal name does not appear with an entry of its own
  in the API pages.
- **Named, not linked.** Another docstring may refer to an internal name. Write the name
  in backticks without `@ref`, since a link needs an entry to land on.
