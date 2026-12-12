# Source comments

The voice for a comment inside the source. The rules in `../../SKILL.md` for all
documentation apply. Its rules for rendered text do not: a comment is never rendered.

## Reader and voice

A comment is read by a developer, or by a physicist auditing the model, who has the code
open and knows Julia and Bifrost's own vocabulary. The code already shows what it does. A
comment supplies what the code cannot show.

- **Terse and factual, in the present tense.** A label of a few words is a complete
  comment.
- **The code's vocabulary.** Internal names, file names, and terms such as "lane" and
  "breakpoint" are right here, where a page under `docs/src` would use physical terms.
- **No teaching.** A comment does not explain the physics to a newcomer. It points to the
  literature or states the equation.

## What a comment is for

- **Why the code takes a form a reader would not expect.**
- **What must stay true.**

  ```julia
  # Each sample is measured independently. The largest normalized error governs
  # acceptance, so a favorable nominal or first sample cannot hide another lane.
  ```

- **A convention, at the point where a slip would silently corrupt a result.** This is
  the playbook's exception to one source of truth.

  ```julia
  # Each column maps one transported transverse axis into lab (H=+y, V=+z).
  ```

- **The equation a block implements, and where it comes from.** The repository's
  conventions keep the physics local and auditable, so the equation sits beside the code,
  in Unicode, with the symbols the code binds, and its source is cited by its key, as
  `bibkey:ulrich1980a`. Such a comment pins the code to its physics. Documentation
  work does not move it to a page or reword it; a Theory page explains the same
  equation for a reader and does not replace the comment.

- **Where a number comes from.** A coefficient cites its source. A tolerance follows the
  playbook's rules for tolerances: it traces to a stated requirement or is marked as
  arbitrary, and a guard is labeled as a guard.
- **What a file owns.** A file that implements a layer or an algorithm may open with a
  header comment that says what the file owns and how its parts relate.

## Issue numbers

A comment states its own reason. It does not cite an issue or a pull request by number.
Git blame and the tracker serve archaeology, as when hunting down a bug. They do not help
someone who has to understand or use the code, and the source is meant to be authoritative
and complete for a reader who has only the code.

- **A comment reads complete with no number in it.** "Segment by segment, not on a
  path-wide average" needs no "(issue #324)" after it.
- **What an issue settled moves into the repository**, because a convention or a
  derivation that lives only in an issue cannot be audited from the code.
  - A convention that can be stated simply is stated in the docstring, or in a comment at
    the point of use. "The sign convention is fixed by issue #87" becomes the convention
    itself, or a pointer to the docstring that states it.
  - A derivation goes where its length and purpose put it. Its result, and what a caller
    needs in order to use or trust the method, go in the docstring, and so may a
    derivation of a few lines. A longer one goes on a Theory page, which the
    docstring links to. Algebra specific to the implementation sits in a comment beside
    the code.
  - A design decision goes in the developers' pages or the architecture
    notes, and the comment points there.

Two exceptions:

- **Open work.** A comment may cite an issue that tracks a known bug the code works
  around, a limitation, or a feature not yet supported, where the reader must check it
  before relying on the code. The number comes out when the issue closes.
- **A fraught determination.** Where settling a point took a contested discussion, the
  source states the outcome, and a comment may cite the issue that holds the argument.

## What a comment leaves out

- What the line already shows.
- History: what the code used to do, what was tried, and the task that prompted a change.
  Git holds that.
- The alternatives that were weighed.

## Form

- **Math in Unicode**, matching the names the code binds. Double-backtick math is for
  rendered text.
- **A citation as the raw token `bibkey:ulrich1980a`**, never a DOI. The work's record,
  with its DOI, is in `src/utils/refs.bib`, entered as `../../SKILL.md` describes. This
  departs from the playbook's `doi:...`. The token stands alone, with no author names,
  journal, or year beside it and no parentheses of its own, as `../../SKILL.md` states:
  "Magnitude follows bibkey:rashleigh1980a."
- **Wrapped at 92 columns**, as the code is.
