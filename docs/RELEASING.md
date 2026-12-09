# Publishing BLADE and retaining download history

Distribution: **blade_spatial** (PyPI normalizes this to `blade-spatial`).
Import: **artifactsRemoval**. Version is defined in `setup.py`, currently `0.2.0`.
The unrelated PyPI project `blade` is already taken; changing capitalization cannot create a new name.

## One-time account setup

1. Create/sign in to your [PyPI account](https://pypi.org/account/register/) and
   enable its required two-factor authentication. TestPyPI is a separate service
   with a [separate account](https://test.pypi.org/account/register/).
2. Create GitHub environments `pypi` and `testpypi` under repository Settings →
   Environments. For `pypi`, configure a required reviewer and release-tag rules
   appropriate for the repository. Ensure the chosen tag contains reviewed code.
3. Under [PyPI account Publishing](https://pypi.org/manage/account/publishing/),
   add a pending GitHub publisher with exactly these values:

   | Field | Value |
   | --- | --- |
   | PyPI project name | `blade_spatial` |
   | Owner | `KummerfeldLab` |
   | Repository | `BLADE` |
   | Workflow filename | `publish.yml` |
   | Environment | `pypi` |

4. Repeat in [TestPyPI Publishing](https://test.pypi.org/manage/account/publishing/),
   using environment `testpypi`. No API token or password belongs in GitHub secrets.
   A pending publisher does not reserve a name; PyPI must still accept it on first upload.
   If the project already exists under your account, add a publisher in that
   project's Publishing settings instead.

## Verify and release

1. Merge the packaging changes after Package checks passes. CI builds the sdist
   and then its wheel, validates metadata, installs the wheel, checks public
   exports outside the source directory, and runs tests on Python 3.8, 3.12, and 3.14.
2. Run **Publish Python package** manually from GitHub Actions to upload to
   **TestPyPI only**. Select the branch/commit you intend to release.
3. In a fresh environment, install production dependencies first and then the
   exact test package from TestPyPI (avoid mixing indexes for dependency selection):

   ```bash
   python -m venv .venv-test
   # Activate .venv-test using the command appropriate to your operating system.
   python -m pip install numpy pandas scipy matplotlib h5py pyarrow
   python -m pip install --index-url https://test.pypi.org/simple/ --no-deps blade_spatial==0.2.0
   python -c "from artifactsRemoval import Artifact_remove, Artifact_remove_HD, run_iterative_edge_cleanup; assert all(callable(x) for x in (Artifact_remove, Artifact_remove_HD, run_iterative_edge_cleanup))"
   ```

4. Create a GitHub Release with tag **`v0.2.0`** pointing to the tested commit.
   Publishing the Release starts production publication. The workflow checks
   that the tag matches the installed package version and waits for any configured
   environment approval. It uploads both distributions using Trusted Publishing.
5. Verify the [project page](https://pypi.org/project/blade-spatial/) and installation
   from the production index in a fresh environment. For later versions, update
   `setup.py`, repeat testing, and create the matching `vX.Y.Z` Release.
   PyPI does not allow overwriting an uploaded distribution filename; do not
   delete/reupload the same version to fix a release.

## Long-term downloads

After a successful production release, set repository Actions variable
`PYPI_METRICS_ENABLED` to `true` in Settings → Secrets and variables → Actions →
Variables. Run **Archive PyPI downloads** manually once data becomes available.
New projects may not appear in PyPI Stats immediately; a 404 or empty response
is a failure/no data, never a zero count.

The workflow runs daily at 12:23 UTC and makes one request to
`https://pypistats.org/api/packages/blade-spatial/overall?mirrors=false`.
It writes to a separate `download-metrics` branch:

- `metrics/blade-spatial/daily.csv`: persistent daily counts; overlapping dates
  replace earlier values, older dates are retained, and retries do not double-count.
- `metrics/blade-spatial/README.md`: observed total and 7/30-day summaries with
  coverage checks, also shown in each Actions run summary.
- `metrics/blade-spatial/latest-response.json`: latest API response and fetch time;
  prior snapshots remain in Git history.

The workflow needs permission to push to `download-metrics`; branch rules must
allow this bot write. It does not push to `main`. Git history provides long-term
storage rather than relying on expiring Actions artifacts. Back up the branch
with normal repository backups.

PyPI Stats retains only 180 days and updates daily. Start archiving soon after
release. Missing dates remain missing; reported totals are **observed archived
downloads**, not unique users or guaranteed lifetime downloads. Known mirrors
are excluded; CI, repeated installs and caching can still affect interpretation.
GitHub installs made before PyPI publication are not counted in PyPI downloads.

Scheduled Actions can be delayed, and public-repository schedules can be disabled
after 60 days without activity. Check the latest metrics date periodically and
re-enable the workflow if needed; do not assume an enabled schedule guarantees
uninterrupted collection. For gaps beyond the rolling window or per-version,
Python-version and country analyses, use the official public BigQuery dataset,
with bounded date filters and query-cost controls.

## Sources

- [Trusted publisher setup](https://docs.pypi.org/trusted-publishers/creating-a-project-through-oidc/)
- [PyPI Stats API and retention](https://pypistats.org/api/)
- [Download statistics and BigQuery](https://packaging.python.org/en/latest/guides/analyzing-pypi-package-downloads/)
- [Package name normalization](https://packaging.python.org/en/latest/specifications/name-normalization/)
- [GitHub scheduled workflows](https://docs.github.com/en/actions/reference/workflows-and-actions/events-that-trigger-workflows#schedule)
