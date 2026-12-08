## What does this PR do?

<!-- One paragraph. Link the issue if there is one. -->

## Phase gate checklist

- [ ] Tests added or updated (unit, property, corpus)
- [ ] `cargo run -p xtask -- ci` passes (fmt, clippy, tests, tolerance lint)
- [ ] The validator accepts every constructed solid (Phase 3+)
- [ ] New tolerance constants? **No** — or annotated `// numeric-const: <reason>`
- [ ] Every fixed bug has a case in `corpus/failures/`
- [ ] Docs updated (`ARCHITECTURE.md`, `TOLERANCE.md`, `DECISIONS.md`)
- [ ] Evaluation results updated if this changes a phase gate
- [ ] Commits signed off (`git commit -s`)

## Notes for reviewers

<!-- Numeric evidence, screenshots, tricky cases, known limitations. -->
