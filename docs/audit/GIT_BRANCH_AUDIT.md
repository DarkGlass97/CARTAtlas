# CARTAtlas — GitHub Branch Audit & Consolidation Plan

**Repository:** `https://github.com/DarkGlass97/CARTAtlas`  
**Audit Date:** `2026-12-10`  
**Audit Mode:** Read-only verification (no branches deleted, merged, rebased, reset, cherry-picked, committed, pushed, or otherwise altered; no repository settings modified).  
**Long-Term Goal:** Consolidate the repository to a single primary `main` branch safely, preserving verified commit history without force-pushing or history rewriting.

---

## 1. Synchronization Verification

### 1.1 Local vs. Live GitHub Remote State

All local branches and remote-tracking references match the live GitHub `origin` remote SHA-for-SHA (`git ls-remote --heads --tags --symref origin`).

| Property | Verified Value |
| :--- | :--- |
| Current local branch | `release/r1` |
| Upstream tracking branch | `origin/release/r1` |
| Local working tree status (pre-audit) | Clean (`## release/r1...origin/release/r1`; `0` staged, `0` unstaged, `0` untracked files) |
| Local `HEAD` SHA | `b88bd5febd22dcd6f946ec9059aa228b62b94067` |
| Local `HEAD` commit date | `2026-12-10 14:31:27 +0300` |
| Local `HEAD` subject | `refactor: reorganize project repository with updated analysis results and documentation` |
| Live GitHub default branch (`HEAD` symref) | `refs/heads/main` -> `ed37702ba37fc7f00904662152135a324680b0b7` |
| Live `refs/heads/main` | `ed37702ba37fc7f00904662152135a324680b0b7` (matches local `main`) |
| Live `refs/heads/phase9-release-remediation` | `6eac4ac0fe0f6de09d2c57eb8a7fa004fe19aab6` (matches local `phase9-release-remediation`) |
| Live `refs/heads/release/r1` | `b88bd5febd22dcd6f946ec9059aa228b62b94067` (matches local `release/r1`) |
| Live GitHub tags | `0` (`none`) |
| Unpushed local commits | `0` |
| Remote commits missing locally | `0` |

### 1.2 Verification of Previously Reported Changes on GitHub

- The previously reported `release/r1` HEAD `82570d74d690c8f9baf6c605184b6f29c0eaa3d7` (`docs(release): Stage 2 sourced CAR-T clinical evidence table and secondary target proposal`) is now `HEAD~1` on `release/r1`.
- Commit `b88bd5febd22dcd6f946ec9059aa228b62b94067` (`128 files changed, 7679 insertions(+), 12602 deletions(-)`) is pushed to `origin/release/r1` and contains the Stage 4, Stage 5, Stage 5B, and Stage 5C deliverables, including:
  - Release documentation and cleanup inventories: `README.md`, `docs/release/PROJECT_SUMMARY.md`, `docs/release/STAGE_4_DATA_ANALYSIS_REPORT.md`, `docs/release/STAGE_4_FINAL_ACCEPTANCE_REVIEW.md`, `docs/release/STAGE_5_REPOSITORY_CLEANUP_REPORT.md`, `docs/release/STAGE_5B_STORAGE_AND_FIGURE_CORRECTION_REPORT.md`, `docs/release/STAGE_5C_FINAL_STORAGE_AUDIT.md`, `docs/release/final_retained_figures.csv`, `docs/release/stage5b_deleted_files_log.csv`, `docs/release/stage5c_deleted_files_log.csv`, and `docs/release/stage5c_raw_source_inventory.csv`.
  - Updated pipelines, tables, figures, and tests: `src/stage4_complementary_analysis.py`, `src/preprocessing/stage4_complementary_adapters.py`, `src/visualize.py`, `src/generate_report.py`, `results/figures/phase8_04_bcell_development_atlas.png`, `results/figures/phase8_05_disease_target_profiles.png`, `results/figures/phase8_07_target_coexpression_combinations.png`, `results/figures/phase8_09_normal_tissue_safety.png`, `results/figures/stage4_01_complementary_primary_cohorts.png`, `results/figures/stage4_02_secondary_targets_eligible_layer.png`, `tests/unit/test_stage4_remediation.py`, and `tests/unit/test_stage5b_measurement_aware_figures.py`.

### 1.3 Repository Hygiene, CI, and Pre-Merge Observations on `b88bd5fe`

- **Restricted file types in `b88bd5fe`:** `0` tracked `.h5ad`, `.pdf`, or `.env` files (`git ls-tree -r --name-only b88bd5febd22dcd6f946ec9059aa228b62b94067` returned zero matches).
- **Largest tracked file in `b88bd5fe`:** `results/figures/phase8_04_bcell_development_atlas.png` (`1,557,917` bytes).
- **GitHub Actions CI trigger:** `.github/workflows/ci.yml` (`CARTAtlas Offline Validation CI`) triggers only on `push` and `pull_request` targeting `branches: [main]`. Consequently, direct pushes to `release/r1` do not automatically trigger CI; opening a Pull Request from `release/r1` into `main` (or merging into `main`) will execute `python -m unittest discover -s tests -v`.
- **Pre-merge path hygiene observation (Stage 6 item):** Active source code, tests, manifests, figures, and Stage 4–5C release documents are clean of user-home paths, except `12` tracked files in `b88bd5fe` match local-path checks, specifically `8` historical audit/Phase 0/Stage 1 records (`audit/PHASE0_REPORT.md`, `audit/data_inventory.csv`, `audit/e8_leftover_paths.txt`, `docs/audit/PHASE9C2_INDEPENDENT_AUDIT.md`, `docs/audit/PHASE9C_NORMAL_BCELL_ATLAS_INTEGRATION.md`, `docs/audit/PHASE9C_NORMAL_BCELL_ATLAS_INTEGRATION_DESIGN.md`, `docs/audit/PHASE9_RECOVERY_BASELINE.md`, `docs/audit/PHASE9_RELEASE_READINESS_AUDIT.md`, plus `docs/release/STAGE_1_REPORT.md` containing the local path pattern) and `3` validation/test files (`src/validation.py`, `tests/unit/test_phase8_integration_validation.py`, `tests/unit/test_provenance.py`) that define/test absolute-path detection rules. Sanitizing or relocating the historical audit path strings can be handled during final Stage 6 release polish if desired.

---

## 2. Complete Branch, Tag, Stash, and Worktree Inventory

### 2.1 Local and Remote Branch Refs

| Ref | Scope | Latest Commit SHA | Latest Commit Date | Total Commits | Ahead of `main` | Behind `main` | Merged into `main` | Unique Commits vs `main` | Still Needed |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `main` | Local | `ed37702ba37fc7f00904662152135a324680b0b7` | `2026-12-08 20:11:12 +0300` | `16` | `0` | `0` | `Yes` | `0` | `Yes (primary default branch)` |
| `origin/main` | Remote | `ed37702ba37fc7f00904662152135a324680b0b7` | `2026-12-08 20:11:12 +0300` | `16` | `0` | `0` | `Yes` | `0` | `Yes (primary default branch)` |
| `phase9-release-remediation` | Local | `6eac4ac0fe0f6de09d2c57eb8a7fa004fe19aab6` | `2026-12-09 22:28:53 +0300` | `18` | `2` | `0` | `No` (merged into `release/r1`) | `2` (`0` outside `release/r1`) | `No (delete only after release/r1 merges to main)` |
| `origin/phase9-release-remediation` | Remote | `6eac4ac0fe0f6de09d2c57eb8a7fa004fe19aab6` | `2026-12-09 22:28:53 +0300` | `18` | `2` | `0` | `No` (merged into `release/r1`) | `2` (`0` outside `release/r1`) | `No (delete only after release/r1 merges to main)` |
| `release/r1` | Local | `b88bd5febd22dcd6f946ec9059aa228b62b94067` | `2026-12-10 14:31:27 +0300` | `22` | `6` | `0` | `No` | `6` | `Temporary (merge into main, then delete)` |
| `origin/release/r1` | Remote | `b88bd5febd22dcd6f946ec9059aa228b62b94067` | `2026-12-10 14:31:27 +0300` | `22` | `6` | `0` | `No` | `6` | `Temporary (merge into main, then delete)` |

### 2.2 Linear Commit Chain (`main..release/r1`)

- `merge-base(main, release/r1)`: `ed37702ba37fc7f00904662152135a324680b0b7`
- `merge-base(phase9-release-remediation, release/r1)`: `6eac4ac0fe0f6de09d2c57eb8a7fa004fe19aab6`
- Cumulative diff `main..release/r1`: `222 files changed, 27558 insertions(+), 12291 deletions(-)`

| Order (from `main`) | Commit SHA | Commit Date | Subject | Contained In |
| :--- | :--- | :--- | :--- | :--- |
| Base (`main`) | `ed37702ba37fc7f00904662152135a324680b0b7` | `2026-12-08 20:11:12 +0300` | `chore(rebrand): rename project references and Git remote from GenoQC to CARTAtlas` | `main`, `phase9-release-remediation`, `release/r1` |
| `+1` | `891d5e4bfd16f58201b33588d1a4626536b204d0` | `2026-12-09 20:58:36 +0300` | `massive changes` | `phase9-release-remediation`, `release/r1` |
| `+2` | `6eac4ac0fe0f6de09d2c57eb8a7fa004fe19aab6` | `2026-12-09 22:28:53 +0300` | `audit: add Phase 0 read-only verification report, data inventories, and audit artifacts` | `phase9-release-remediation`, `release/r1` |
| `+3` | `89e0193e9f5171525b946ffe62c886146fb5b661` | `2026-12-09 22:46:07 +0300` | `chore(release): Stage 1 audit re-check and doc/path fixes on release/r1` | `release/r1` |
| `+4` | `c995b399e9885ffac41183971df6bc6a76f79cc6` | `2026-12-09 22:56:12 +0300` | `chore(release): add MIT LICENSE (2026 DarkGlass97) and record Stage 1 decisions` | `release/r1` |
| `+5` | `82570d74d690c8f9baf6c605184b6f29c0eaa3d7` | `2026-12-09 23:00:43 +0300` | `docs(release): Stage 2 sourced CAR-T clinical evidence table and secondary target proposal` | `release/r1` |
| `+6` (`HEAD`) | `b88bd5febd22dcd6f946ec9059aa228b62b94067` | `2026-12-10 14:31:27 +0300` | `refactor: reorganize project repository with updated analysis results and documentation` | `release/r1` |

### 2.3 Tags, Stashes, and Worktrees

| Object Type | Count | Verified Details |
| :--- | :--- | :--- |
| Tags (local and remote) | `0` | None |
| Stashes | `0` | None |
| Worktrees | `1` | Primary repository worktree only, checked out at `b88bd5f [release/r1]` |

---

## 3. History Comparison & Consolidation Recommendations

### 3.1 Branch Classification

| Branch (Local & Remote) | Classification | Rationale |
| :--- | :--- | :--- |
| `main` / `origin/main` | `KEEP` | Primary default branch on GitHub (`origin/HEAD -> refs/heads/main`). Target branch for final single-branch structure. |
| `release/r1` / `origin/release/r1` | `MERGE INTO MAIN` | Strictly ahead of `main` by `6` linear commits (`0` behind, `0` divergence). Merge into `main`, verify CI and local tests, then `DELETE AFTER VERIFICATION`. |
| `phase9-release-remediation` / `origin/phase9-release-remediation` | `DELETE AFTER VERIFICATION` | Both commits (`891d5e4b`, `6eac4ac0`) are direct ancestors of `release/r1` (`0` unique commits relative to `release/r1`), but NOT yet in `main`. Delete only *after* `release/r1` is merged into `main` and `git branch -a --merged main` confirms inclusion. |
| Unexpected / orphaned branches | `INVESTIGATE` (`0` found) | Live `git ls-remote` confirmed no extra remote branches or tags exist beyond `main`, `phase9-release-remediation`, and `release/r1`. |

### 3.2 Safest Consolidation Route

Because `main` (`ed37702b`) is a direct ancestor of `release/r1` (`b88bd5fe`) with `0` commits behind (`git rev-list --left-right --count main...release/r1` = `0	6`), consolidating into `main` requires **zero rebasing, zero conflict resolution, and zero force-pushing**:

1. **Recommended — Option A (GitHub Pull Request `release/r1` -> `main` using a standard Merge Commit):**
   - Opening a PR targeting `main` automatically runs `.github/workflows/ci.yml` (`CARTAtlas Offline Validation CI`) *before* advancing `main`.
   - Selecting **Create a merge commit** (avoiding squash or rebase merges) preserves all 6 exact commit SHAs (`891d5e4b` through `b88bd5fe`), maintains `ed37702b` as first-parent pre-merge `main`, keeps `phase9-release-remediation` (`6eac4ac0`) verifiable via `git branch --merged main`, and creates a clear audit record on GitHub.
2. **Alternative — Option B (Local fast-forward merge `git merge --ff-only release/r1` into `main`):**
   - Advances `main` directly from `ed37702b` to `b88bd5fe` with a strictly linear history and zero merge commit, then triggers GitHub Actions CI upon `git push origin main`.
   - Equally conflict-free, but runs CI *after* updating `main` rather than gating the merge beforehand.
3. **Actions to Avoid:**
   - **Do NOT** force-push `release/r1` onto `main` (`git push --force`).
   - **Do NOT** squash-merge `release/r1` into `main` (squashing discards the intermediate commit SHAs, breaks `git branch --merged main` verification for `phase9-release-remediation`, and would require force-deleting `phase9-release-remediation` and `release/r1` with `-D`).
   - **Do NOT** delete `phase9-release-remediation` before `release/r1` has been merged into `main`.

---

## 4. Safe Step-by-Step Migration Plan (Not Executed)

### Step 0 — Pre-Flight Check & Rollback Snapshot

Before migrating, decide whether to commit this audit report (or any Stage 6 cleanup) on `release/r1` first so the working tree is clean, then create a lightweight safety tag (or record the pre-merge SHA) on `main`:

```bash
git status --short --branch
git fetch origin
git rev-parse main origin/main phase9-release-remediation origin/phase9-release-remediation release/r1 origin/release/r1

# Optional immutable rollback tag at current main (ed37702ba37fc7f00904662152135a324680b0b7)
git tag -a pre-r1-main-backup ed37702ba37fc7f00904662152135a324680b0b7 -m "Pre-release/r1 consolidation snapshot of main"
```

### Step 1 — Merge `release/r1` into `main`

Choose either **Option A (recommended)** or **Option B**:

- **Option A — GitHub Pull Request (CI-gated merge commit):**
  1. On GitHub (`https://github.com/DarkGlass97/CARTAtlas`), open a Pull Request with `base: main` and `compare: release/r1`.
  2. Wait for the `CARTAtlas Offline Validation CI` (`offline-tests`) check to pass.
  3. Merge using **Create a merge commit** (do not choose Squash or Rebase).
  4. Sync local `main`:

```bash
git checkout main
git pull --ff-only origin main
```

- **Option B — Local Fast-Forward Merge:**

```bash
git checkout main
git pull --ff-only origin main
git merge --ff-only release/r1
git push origin main
```

### Step 2 — Post-Merge Verification Gate (Mandatory Before Any Deletion)

Confirm every item below succeeds before deleting any branch:

```bash
# 1. Verify both superseded branches (local and remote) are reachable from main
git branch -a --merged main

# 2. Verify live GitHub default branch symref still points to main
git ls-remote --symref origin HEAD

# 3. Verify offline test suite passes on main
MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests -v
```

Also verify in GitHub Actions that the `CARTAtlas Offline Validation CI` run triggered by `main` succeeded with `0` failures.

### Step 3 — Safe Non-Force Branch Cleanup

Only after Step 2 confirms both branches appear under `git branch -a --merged main` and CI passes on `main`, delete the superseded branches without force flags (`-d`, never `-D`):

```bash
# Delete superseded remote branches on GitHub
git push origin --delete phase9-release-remediation
git push origin --delete release/r1

# Delete superseded local branches safely (fails if not merged into main)
git branch -d phase9-release-remediation
git branch -d release/r1

# Prune stale remote-tracking references
git fetch --prune origin
```

### Step 4 — Final Single-`main` Verification

Confirm only `main` and `origin/main` remain:

```bash
git branch -a
git ls-remote --heads origin
git status --short --branch
```

Expected state after Step 4:
- `git branch -a` lists only `* main`, `remotes/origin/HEAD -> origin/main`, and `remotes/origin/main`.
- `git ls-remote --heads origin` lists only `refs/heads/main`.
- `git status --short --branch` reports `## main...origin/main` with a clean working tree.

---

*Audit completed read-only. Zero Git branches, commits, tags, remote references, or repository settings were modified during this audit.*
