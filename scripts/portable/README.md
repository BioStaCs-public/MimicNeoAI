# Linux x86_64 CPU bundle

On the fork, select **Actions → Linux Portable → Run workflow** on the default branch. The build job creates one archive and its SHA-256 checksum. Download the `linux-x86_64-cpu` artifact after all five checks pass. Artifacts expire after seven days. The workflow does not create a tag or publish a release.

Each job verifies and extracts the same archive on an Ubuntu runner. A fresh Ubuntu 22.04, Ubuntu 24.04, Debian 12, Rocky Linux 8 or Rocky Linux 9 container then runs the extracted software offline as a non-root user. The directory is read-only and its path contains a space. The checks cover the CLI, native library imports, a CPU forward pass with fixed synthetic inputs and weights, transcript filtering and candidate prioritisation. They do not test external tools, trained models, reference databases or end-to-end sequencing workflows.

## Local build

From the repository root on x86_64 Linux, choose a new directory outside the checkout. The build requires Bash, Git, curl, GNU coreutils, sed, grep, GNU tar and XZ Utils. It packages the committed application at HEAD, not uncommitted changes.

```bash
bash scripts/portable/build.sh /tmp/mimicneoai-build
cd /tmp/mimicneoai-build/dist
sha256sum -c SHA256SUMS
tar -xJf mimicneoai-*-linux-x86_64.tar.xz
```

Only the files in `dist/` are for distribution. The build pins the standalone interpreter and wheels by SHA-256. It creates a private reporter-only build of VAtools for the bundle; the standard Python installation still uses upstream VAtools. See [COMPONENTS.txt](COMPONENTS.txt) for details.
