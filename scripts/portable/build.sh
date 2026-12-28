#!/usr/bin/env bash
# Build from the checked-out commit. Use a fresh directory outside the source tree.
set -euo pipefail
here=$(dirname "$(realpath "$0")")
repo=$(realpath "$here/../..")
mkdir "$1"
work=$(realpath "$1")
cd "$work"
mkdir wheels source dist
git -C "$repo" archive HEAD | tar -xf - -C source

# The standalone interpreter is also used to build the wheel.
curl -fsSL --retry 3 -o cpython.tar.gz \
    'https://github.com/astral-sh/python-build-standalone/releases/download/20261215/cpython-3.13.18%2B20261215-x86_64-unknown-linux-gnu-install_only_stripped.tar.gz'
echo 'ff74eb4cbfedf13968cb04545b4626bbcd1c05bf976f7dbaa625cb5143ef44b7  cpython.tar.gz' | sha256sum -c -
tar -xzf cpython.tar.gz
py=$work/python/bin/python3
"$py" -I -B -m pip --isolated --disable-pip-version-check download \
    --no-deps --only-binary=:all: --require-hashes -r "$here/requirements.txt" -d wheels

# The rest of the build is offline. Do not copy the build environment into the archive.
"$py" -I -B -m venv builder
pip=(builder/bin/python -I -B -m pip --isolated --disable-pip-version-check)
"${pip[@]}" install --no-index --find-links wheels setuptools wheel
"${pip[@]}" wheel --no-deps --no-build-isolation --no-index --wheel-dir wheels ./source
mv wheels/vatools-6.1.0-py3-none-any.whl upstream.whl
"$py" -I -B "$here/compact.py" reporter upstream.whl wheels
wheel=(wheels/mimicneoai-*.whl)
version=$(basename "${wheel[0]}" | cut -d- -f2)
"$py" -I -B -m pip --isolated --disable-pip-version-check install \
    --prefix "$work/packages" --ignore-installed --no-index --no-compile --no-cache-dir \
    --find-links wheels --only-binary=:all: "mimicneoai[cryptic,immunogenicity,train]==$version"

label=$(PYTHONPATH="$work/source" "$py" -B -s -c 'from mimicneoai import __version_label__; print(__version_label__)')
name="mimicneoai-$label-linux-x86_64"
root="$work/$name"
mkdir -p "$root"/{runtime,bin,libexec,config}
mv python "$root/runtime/"
py=$root/runtime/python
site=$py/lib/python3.13/site-packages
cp -a packages/share/. "$py/share/"

# Rebase the console scripts and expose only the two public commands.
for script in packages/bin/*; do
    grep -Eq '^#!.*/python3(\.13)?$' "$script"
    install -m 755 "$script" "$py/bin/"
    sed -i -f "$here/shebang.sed" "$py/bin/${script##*/}"
done
"$py/bin/python3" -I -B "$here/compact.py" assemble "$work/packages/lib/python3.13/site-packages" "$site"
ln -s ../runtime/python/bin/ref-transcript-mismatch-reporter "$root/libexec/"
install -m 755 "$here/launch" "$root/bin/launch"
for cmd in mimicneoai mimicneoai-train-immunogenicity; do
    ln -s launch "$root/bin/$cmd"
done
cp "$site"/mimicneoai/config/*.{yaml,tsv} "$root/config/"
cp source/LICENSE "$here/README.txt" "$here/COMPONENTS.txt" "$root/"
"$py/bin/python3" -I -B -m pip --disable-pip-version-check --no-cache-dir check
"$root/bin/mimicneoai" --version

export TZ=UTC
epoch=$(git -C "$repo" show -s --format=%ct HEAD)
tar --sort=name --owner=0 --group=0 --numeric-owner --mtime="@$epoch" \
    --exclude='__pycache__' --exclude='*.pyc' \
    -I 'xz -8 -T4 --block-size=64MiB --memlimit-compress=3GiB' \
    -cf "dist/$name.tar.xz" "$name"
cd dist
sha256sum "$name.tar.xz" | tee SHA256SUMS
