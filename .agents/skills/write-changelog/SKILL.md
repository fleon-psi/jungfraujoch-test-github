---
name: write-changelog
description: Write the docs/CHANGELOG.md section for a release - only when the maintainer asks, once per release branch, rewritten from scratch from the full commit range as a handful of user-facing one-liners. Use when asked to "write the changelog", "finalize the release notes" or "prepare the release".
---

# Write the changelog

The rules are in AGENTS.md "Changelog" (for users, once before the merge into main, condensed,
facts not development story, general beats specific, no sample identities). This is the procedure.

## When not to

- Not as part of a feature, fix or performance commit; that goes in the commit message.
- Not as an edit of an existing section: the owner does not want incremental changelogs. Agents
  never touch `docs/CHANGELOG.md`; a coordinator strips any changelog hunk from an agent branch
  before merging (`git diff --stat <branch> -- docs/CHANGELOG.md`).

## Procedure

1. Confirm the request names this release and that the branch content is final.
2. Take the whole range: `git log --no-merges --format='%h %s%n%b' <previous release tag>..HEAD`,
   and the previous section of `docs/CHANGELOG.md` for the style and the version header format
   (`docs/VERSIONING.md` for the numbering).
3. Group the commits by theme (processing quality, speed, readers/formats, broker/online, writer,
   viewer/frontend, build/packaging, documentation). Development detours, reverted work and
   measurement notes drop out here.
4. Write **one section from scratch**: a handful of one-liners, each a capability or behaviour a
   user will notice, stated as fact ("Significantly faster processing of serial data"; "Rugnux
   reads miniCBF natively"). Fold connected commits into one line. No function names, no
   percentages from one dataset, no sample identities (standard test proteins and open-arm PDB ids
   are the only allowed names, and rarely needed).
   Open the section with the standard thank-you line, above the bullets: "We thank all users of Rugnux
   and Jungfraujoch for their useful contributions."
5. Replace the old draft section if one exists; never append bullets to it.
6. Run `grep` over the new text for private dataset names before showing it.
7. Hand the section to the maintainer; the version bump itself is `VERSION` + `update_version.sh`
   (AGENTS.md "OpenAPI is the single source of truth") and is a separate, requested step. Never
   push.
