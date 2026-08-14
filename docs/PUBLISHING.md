# Publishing to GitHub

The public repository is `Shivamshaiv/certified-hvdh-resampling`.  Preserve the
development history imported from the user's verified bundle and publish the
audited release commit, not a regenerated repository.  The bundle remains the
read-only `bundle-source` provenance remote; `origin` already names GitHub.

Release work is pushed on the audited `codex/certified-resampling` branch and
submitted as a draft pull request rather than pushed directly to `main`:

```bash
git push -u origin codex/certified-resampling
gh pr create --draft --base main --head codex/certified-resampling
```

For HTTPS authentication, use the corresponding HTTPS remote instead.  Do not
commit personal access tokens or credentials.

Before each public release or release PR:

1. run the release and sanitizer matrices in `REPRODUCIBILITY.md`;
2. run the complete 90-case Arb validator;
3. run the four-case normalized-inverse C++/Arb replay;
4. run the five-case complete-`B` replay and four-axis/48-row forward-`A`
   replay, including their mutation regressions;
5. run both the C++ and Python oracles for the finite recursive witness;
6. rebuild, render, visually inspect, and hash the theorem PDF;
7. review `CLAIM_LEDGER.md`, `PROOF_MAP.md`, and `NOVELTY_AUDIT.md`;
8. confirm the CFF metadata, MIT license, and authorship;
9. retain the prominent statement that this is not a complete practical
   `O(n log n)` multiplier; and
10. publish a release only from the exact tested commit.

Never commit access tokens, generated build trees, virtual environments, or
machine-local benchmark caches.
