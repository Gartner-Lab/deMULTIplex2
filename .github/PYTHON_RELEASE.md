# Publish deMULTIplex2 for Python

Python versions come from `python/pyproject.toml` and are independent of R releases.
Use the [Publish Python workflow](https://github.com/Gartner-Lab/deMULTIplex2/actions/workflows/publish-python.yml) on `main`. Package tests and R release tags do not publish to PyPI.

## First release

Configure a [pending Trusted Publisher](https://docs.pypi.org/trusted-publishers/creating-a-project-through-oidc/) on PyPI.

| Account settings | Project | Owner | Repository | Workflow | Environment |
| --- | --- | --- | --- | --- | --- |
| [PyPI](https://pypi.org/manage/account/publishing/) | demultiplex2 | Gartner-Lab | deMULTIplex2 | publish-python.yml | pypi |

Restrict the `pypi` GitHub deployment environment to the `main` branch in repository settings. Keep package index tokens out of repository secrets. Only the isolated upload job can request an identity token.

## Each release

1. Review the Python version, examples, documentation and [comparisons with R](../python/validation/README.md). Merge the reviewed source and confirm the package checks passed.
2. In GitHub Actions, select **Publish Python → Run workflow** on `main` and enter the exact Python version. The workflow builds the source distribution and wheel, checks their metadata and runs the tests. A clean environment installs the local wheel and checks the bundled PBMC assignments before upload.
3. The release job publishes those files directly to PyPI. A separate job verifies both published SHA-256 hashes, installs the pinned wheel from PyPI and checks the PBMC assignments again.
4. If an upload succeeded but a later job failed, inspect the index and use **Re-run failed jobs** on the original run to keep the original artifacts. If the package itself needs a fix, increment the version and rebuild.
5. Confirm the installation commands, website and skill refer to the public release.
