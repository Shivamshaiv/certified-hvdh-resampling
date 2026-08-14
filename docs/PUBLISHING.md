# Publishing to GitHub

The intended public repository is `Shivamshaiv/certified-hvdh-resampling`.
Preserve the development history imported from the user's bundle and publish
the audited release commit, not a regenerated repository.

After creating the empty repository, retain the bundle as a provenance remote
and add the public remote:

```bash
git remote rename origin bundle-source
git remote add origin git@github.com:Shivamshaiv/certified-hvdh-resampling.git
git push -u origin HEAD:main
```

For HTTPS authentication, use the corresponding HTTPS remote instead.  Do not
commit personal access tokens or credentials.

Before the first public push:

1. run the release and sanitizer matrices in `REPRODUCIBILITY.md`;
2. run the complete 90-case Arb validator;
3. run the four-case C++/Arb exact-record replay;
4. review `CLAIM_LEDGER.md`, `PROOF_MAP.md`, and `NOVELTY_AUDIT.md`;
5. confirm the CFF metadata, MIT license, and authorship;
6. retain the prominent statement that this is not a complete practical
   `O(n log n)` multiplier; and
7. publish a release only from the exact tested commit.

Never commit access tokens, generated build trees, virtual environments, or
machine-local benchmark caches.
