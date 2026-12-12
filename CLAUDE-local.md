## Daughter sessions

A cloud daughter session that changes code runs on Opus.

## Branches

Push a session's work to a branch named `work/<topic>`, never to one named `claude/…` or
`codex/…`, whatever branch the session was started on. The owner authorizes `work/<topic>`
branches. The pre-push hook and the `ai-mentions` check refuse the others.
