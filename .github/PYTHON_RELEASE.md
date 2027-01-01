# Publish deMULTIplex2 for Python

Python versions come from `python/pyproject.toml` and are independent of R releases.
Use the [Publish Python workflow](https://github.com/Gartner-Lab/deMULTIplex2/actions/workflows/publish-python.yml) on `main`. Package tests and R release tags do not publish to either index.

## First release

Configure a [pending Trusted Publisher](https://docs.pypi.org/trusted-publishers/creating-a-project-through-oidc/) separately on each index.

| Account settings | Project | Owner | Repository | Workflow | Environment |
| --- | --- | --- | --- | --- | --- |
| [TestPyPI](https://test.pypi.org/manage/account/publishing/) | demultiplex2 | Gartner-Lab | deMULTIplex2 | publish-python.yml | testpypi |
| [PyPI](https://pypi.org/manage/account/publishing/) | demultiplex2 | Gartner-Lab | deMULTIplex2 | publish-python.yml | pypi |

Restrict both GitHub deployment environments to the `main` branch in repository settings. Keep package index tokens out of repository secrets. Only the two isolated upload jobs can request an identity token.

## Each release

1. Review the Python version, examples, documentation and [comparisons with R](../python/validation/README.md). Merge the reviewed source and confirm the package checks passed.
2. In GitHub Actions, select **Publish Python → Run workflow** on `main` and enter the exact Python version. This initiates both uploads. The workflow builds one source distribution and wheel, checks their metadata and tests the wheel.
3. After uploading to TestPyPI, the workflow verifies the SHA-256 hashes of both files. It installs dependencies from PyPI and the pinned wheel alone from TestPyPI in a clean environment. It checks the assignments on the bundled PBMC example before publishing the same files to PyPI. It then repeats the verification on PyPI.
4. If an upload succeeded but a later job failed, inspect the index and use **Re-run failed jobs** on the original run to keep the original artifacts. If the package itself needs a fix, increment the version and rebuild.
5. Confirm the installation commands, website and skill refer to the public release.
