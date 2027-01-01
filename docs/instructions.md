# Instructions
## 8. Part 5 — Ponytail audit, refactor, and review

Run these in order.

1. **Audit.**
   ```
   ponytail-audit
   ```
   Have the agent analyse the whole project and produce a list of
   optimisation/simplification opportunities for the retained pipeline.

2. **Refactor.** Run `ponytail-full` and give the agent exactly this prompt:

   ```
   Based on the previous Ponytail audit, implement the
   recommended code simplifications.

   Prioritize high-impact, low-risk improvements.
   Preserve all existing functionality, numerical behavior,
   and public interfaces.

   Implement changes incrementally and run the relevant
   tests after each batch.
   ```

3. **Review.** After the refactor completes, run
   ```
   ponytail-review
   ```
   to check the changes are correct, then have the agent fix every issue found.
   Re-run `Rscript scripts/run_tests.R --scope all` after the fixes.

## 9. Commits (per `commit_rule.md`, no push)

Create one focused Conventional Commit per step, for example:

- `chore: remove ablation, Hessian and pilot inference paths and outputs`
- `refactor(npe): keep a single-round cross-validation only`
- `test(npe): enable and document SBC coverage in the cross-validation`
- `docs: make the reference MCMC the sole production posterior`
- `refactor(mcmc): drop ablation-only proposal and start hooks`
- `docs: rewrite scenarios provenance for the reference MCMC`
- `docs(manuscript): rebuild without NPE production references`
- `refactor: apply ponytail audit simplifications`
- `fix: address ponytail review findings`

Follow the format `<type>(scope): <description>`, mark any breaking change with
`!` and a `BREAKING CHANGE:` footer, review the staged diff before committing,
and exclude unrelated changes, temporary files, and secrets. **Do not push.**
