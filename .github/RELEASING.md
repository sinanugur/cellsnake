# Publishing cellsnake 2.x

## One-time setup

1. In the [GitHub repository environments](https://github.com/sinanugur/cellsnake/settings/environments), create `pypi`. Restrict deployments to tags matching `v2.*` and enable a required reviewer where available. Check the review policy before the first upload.
2. As a PyPI project owner, open [Publishing for cellsnake](https://pypi.org/manage/project/cellsnake/settings/publishing/). Add a [GitHub Trusted Publisher](https://docs.pypi.org/trusted-publishers/adding-a-publisher/) with the exact settings below.

| Field | Value |
| --- | --- |
| Owner | `sinanugur` |
| Repository | `cellsnake` |
| Workflow filename | `publish-pypi.yml` |
| Environment | `pypi` |

Only the PyPI publishing job requests an OpenID Connect token. Leave PyPI passwords and API tokens out of the repository.

### Docker Hub

1. Create a [Docker Hub personal access token](https://app.docker.com/settings/personal-access-tokens) for `sinanugur` with Read and Write access.
2. Create a [GitHub environment](https://github.com/sinanugur/cellsnake/settings/environments) named `dockerhub`. Allow deployments from tags matching `v*` for release events and from the branch `main` for manual runs. Add the token as an environment secret named `DOCKERHUB_TOKEN`. Leave required reviewers off for automatic publishing.

Publishing a GitHub release starts [Publish cellsnake to Docker Hub](https://github.com/sinanugur/cellsnake/actions/workflows/publish-docker.yml). A tag push or a draft alone does not start it. The release tag must be `v` followed by the version in `cellsnake/VERSION` at that commit.

To publish an existing release, open that workflow, choose **Run workflow**, keep the branch set to `main`, and enter the published tag (for example, `v2.0.0`). Both runners use the same tagged commit. For `v2.0.0` only, the build takes `Dockerfile`, `.dockerignore` and `locks/linux-aarch64.txt` from [the tested packaging update](https://github.com/sinanugur/cellsnake/commit/68d43dfd0584ac16eb9758cf09578f3521f5cf42). The release tag and application code stay unchanged.

The workflow builds on native Linux AMD64 and ARM64 runners. Both builds must succeed before it publishes a shared tag such as `sinanugur/cellsnake:2.0.1`. Prereleases get only their version tag. The current stable GitHub release also gets `latest`. After publication, check the workflow summary and inspect the image with `docker buildx imagetools inspect sinanugur/cellsnake:2.0.1`, substituting the release version.

## Stable release

1. Merge the tested changes into `main`. Verify all release checks, including both native Docker builds, on the commit to be tagged and check the hosted documentation. The manual workflow must be present on the default branch.
2. Create an annotated tag matching `v` plus the contents of `cellsnake/VERSION`. Its message becomes the release notes. Push that tag and wait for the **cellsnake release checks** run on the tag, including the GitHub draft job.
3. Review the draft and its source distribution, wheel, checksums and offline manual. Record the numeric tag run ID from the Actions URL. Use these artifacts throughout. Local `dist/` files can be from an earlier build with the same version.
4. Dispatch the PyPI workflow on the stable tag using the GitHub CLI. For example, after setting `RUN_ID` to the tag run ID for 2.0.0, run

   ```bash
   gh workflow run publish-pypi.yml --ref v2.0.0 -f run_id="$RUN_ID"
   ```

   The workflow checks the tag, commit, workflow result, draft job and checksums. It uploads only the verified wheel and source archive. Review the deployment in the `pypi` environment before approving it. Branches and release candidates fail verification.
5. Check both files and their SHA-256 values on PyPI. In a fresh analysis environment install the published version, run `cellsnake doctor` and try the offline demo. Publish the GitHub draft after verification.
6. Download `bioconda-recipe` from the same tag run. Verify its URL and digest against the PyPI source archive. Update [the existing recipe](https://github.com/bioconda/bioconda-recipes/tree/master/recipes/cellsnake) and follow the [Bioconda update process](https://bioconda.github.io/contributor/updating.html). After it lands, test the pinned installation in the README in a new environment.

If a PyPI upload fails, check the files already accepted by PyPI before retrying. Never replace a published version with different bytes.
