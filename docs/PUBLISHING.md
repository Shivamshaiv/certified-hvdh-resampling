# Publishing to GitHub

The repository is already initialized locally on branch `main`.  After creating an
empty GitHub repository named `provable-nlogn-mul` under `Shivamshaiv`, run:

```bash
git remote add origin git@github.com:Shivamshaiv/provable-nlogn-mul.git
git push -u origin main
```

For HTTPS authentication, use the corresponding HTTPS remote instead.  Do not
commit personal access tokens or credentials.

Before the first public push, review the project name, license, authorship, and
claim language.  In particular, retain the prominent statement that the current
M0/M1 research milestone is not yet a complete `O(n log n)` implementation.
