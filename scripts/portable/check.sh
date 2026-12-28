#!/usr/bin/env bash
# Test the installed archive from a writable scratch directory, without a checkout.
set -euo pipefail
here=$(dirname "$(realpath "$0")")
root=$(realpath "$1")
work=$(mktemp -d)
cd "$work"
cat /etc/os-release
test "$(id -u)" != 0
test -s "$root/config/paths.yaml"
test -s "$root/config/epitope_tiering.tsv"
mkdir tools
ln -s "$(command -v dirname)" tools/dirname
ln -s "$(command -v readlink)" tools/readlink
cp "$here/fixtures/"*.tsv "$here/fixtures/sample.vcf" .
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XDG_CACHE_HOME="$work/cache"
(
    export PATH="$root/bin:$work/tools" PYTHONHOME=/missing PYTHONPATH=/missing
    version=$(mimicneoai --version)
    echo "$version"
    [[ "mimicneoai-${version#mimicneoai }-linux-x86_64" == "${root##*/}" ]]
    mimicneoai --help
    for cmd in cryptic microbial mutation-derived tiering immunogenicity-prediction mimicry rsem download_database; do
        mimicneoai "$cmd" --help >/dev/null
        echo "$cmd --help OK"
    done
    mimicneoai-train-immunogenicity --help >/dev/null
    python="$root/runtime/python/bin/python3"
    "$python" -I -B -m pip --no-cache-dir --disable-pip-version-check check
    "$python" -I -B "$here/cpu_check.py"
    "$root/libexec/ref-transcript-mismatch-reporter" sample.vcf -f hard
    mimicneoai tiering --sample s --antigen-class mutation-derived --binding binding.tsv \
        --annotated annotated.tsv --candidate-peptides candidates.tsv --expression expression.tsv -o out
)
sha256sum -c "$here/fixtures/SHA256SUMS"
