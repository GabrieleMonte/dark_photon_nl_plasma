# Publishing this reviewed handoff

This package is prepared on the review branch **`fabri/results-2027-01-02`**, based on `99e5f3b`. Its changes are confined to `fabri/`. Publishing the branch does not merge it into Gab's `main`, change his summary, or launch any jobs.

## Authentication observed during preparation

GitHub **recognized and accepted the public key** corresponding to:

```text
/home/fevassallo/.ssh/id_ed25519_github
```

However, this Codex session's configured forwarded SSH-agent socket did not exist, and non-interactive authentication could not finish. This is different from evidence that the key must be replaced. No key, SSH configuration, GitHub permission or remote URL was modified.

Use a terminal where you can answer the key's passphrase prompt. First try:

```bash
ssh -T git@github.com
```

A successful GitHub greeting confirms authentication; GitHub's test may exit with code 1 because it provides no shell. If authentication still fails, start an agent and unlock the existing key:

```bash
eval "$(ssh-agent -s)"
ssh-add /home/fevassallo/.ssh/id_ed25519_github
ssh -T git@github.com
```

Enter any passphrase in that terminal, not in chat. If you do not know it, do not overwrite the existing key: use another already authenticated terminal or account setup and ask for help with that specific error. A fresh agent in this terminal does not automatically repair the agent forwarded into an already-running Codex session; publishing directly from the terminal avoids that dependency.

## Push the prepared package

In the same authenticated terminal:

```bash
cd /staging/f/fevassallo/Projects/Dark_Photons_NL/GitHub/dark_photon_nl_plasma
python3 fabri/python/publish.py
```

The helper checks the branch, clean worktree, exact repository and fabri-only diff. It uploads the **67 reviewed Git LFS objects first**, then pushes the branch without forcing, and verifies the remote commit. It does not merge or open a pull request. The payload is about 829 MB; transfer time depends on the connection and GitHub LFS availability/quota.

It uses installed Git LFS if available, otherwise the official checksum-verified binary placed in this machine's ignored `fabri/.work/` during preparation. The binary is not committed. On another machine, install Git LFS using the [official installation instructions](https://github.com/git-lfs/git-lfs#installing), then run the helper. No root `.gitattributes`, `.lfsconfig` or global Git configuration was altered. This preparation machine has repository-local LFS filter settings in Git metadata pointing to the ignored tool; keep that tool until replacing it with an installed Git LFS. These local settings are not part of the commit.

After a successful push, review it at:

[Fabri handoff branch](https://github.com/GabrieleMonte/dark_photon_nl_plasma/tree/fabri/results-2027-01-02/fabri)

GitHub branch protection, missing write access or an LFS quota error are separate from successful SSH authentication. If one appears, retain the prepared local commit and report the exact error; do not force-push or bypass LFS by committing the raw binaries.
