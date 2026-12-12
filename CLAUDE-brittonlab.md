# Claude notes

The shared Claude Code guidance is maintained in `CLAUDE-brittonlab.md`. General agent
instructions are imported above from `AGENTS.md`. Repository-local Claude notes take
precedence where they differ from the shared guidance.

## Model tier and effort

Tier and effort are separate knobs — low effort on a frontier tier still bills at frontier
rates. Pick the cheapest tier that fits the turn.

- Default to Sonnet. Haiku for purely mechanical stretches: git, running tests,
  grep/glob, file moves, trivial edits, merge fixups, pushes.
- Opus or Fable only for reasoning-heavy turns; drop back to Sonnet afterwards.
- Keep effort at a medium floor; raise it per turn for hard reasoning.

## Subagents and concurrency

Parallel fan-out is a deliberate pattern: short, limited-scope high-cost instances
alongside longer-running low-cost ones. Each subagent returns a distilled summary, not
raw exploration.

- Ask first — stating agent count, each agent's tier, and its scope — before a fan-out
  that includes any high-cost-tier (Opus/Fable) subagent.
- No approval needed for a single subagent of any tier, or a fan-out where every agent is
  low-cost-tier (Sonnet or Haiku).
