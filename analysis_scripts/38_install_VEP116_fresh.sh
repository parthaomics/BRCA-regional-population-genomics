#!/usr/bin/env bash
set -euo pipefail

PROJECT="/mnt/c/BRCA_October26"
VEP_DIR="$PROJECT/software/ensembl-vep-116-fresh"

cd "$PROJECT"
exec > >(tee logs/38_install_VEP116_fresh.log) 2>&1

echo "=== Installing prerequisites ==="
sudo apt-get update
sudo apt-get install -y \
    git curl wget ca-certificates unzip \
    build-essential zlib1g-dev libbz2-dev liblzma-dev \
    libcurl4-openssl-dev libssl-dev \
    tabix samtools \
    libarchive-zip-perl libdbi-perl \
    libjson-perl libwww-perl libtry-tiny-perl \
    libset-intervaltree-perl libperlio-gzip-perl \
    libmodule-build-perl libhtml-tableextract-perl \
    libtest-exception-perl libtest-warnings-perl \
    libtest-deep-perl

echo "=== Checking previously missing dependencies ==="
perl -MModule::Build -MHTML::TableExtract \
     -MTest::Exception -MTest::Warnings -MTest::Deep \
     -e 'print "Dependency checks passed\n"'

echo "=== Downloading fresh VEP release 116 source ==="
if [ -e "$VEP_DIR" ]; then
    echo "STOP: fresh-install directory already exists."
    echo "No existing installation will be overwritten."
    exit 1
fi

git clone --depth 1 --branch release/116 \
    https://github.com/Ensembl/ensembl-vep.git "$VEP_DIR"

cd "$VEP_DIR"

test "$(git branch --show-current)" = "release/116"
git rev-parse HEAD \
    > "$PROJECT/metadata/VEP116_fresh_software_commit.txt"

echo "=== Installing the matching API and HTS support ==="
perl INSTALL.pl --AUTO a --NO_UPDATE

echo "=== Checking VEP module loading ==="
perl -I modules -I . -I Bio \
    -MBio::EnsEMBL::VEP::Config \
    -MBio::EnsEMBL::VEP::Runner \
    -MBio::EnsEMBL::VEP::OutputFactory::VEP_output \
    -e 'print "VEP module-loading checks passed\n"'

echo "=== Checking command-line startup ==="
perl ./vep --help \
    > "$PROJECT/logs/38_VEP116_fresh_help.txt" 2>&1

head -n 20 "$PROJECT/logs/38_VEP116_fresh_help.txt"

date -u '+%Y-%m-%dT%H:%M:%SZ' \
    > "$PROJECT/metadata/VEP116_fresh_installation_date.txt"

echo
echo "FRESH VEP SOFTWARE INSTALLATION CHECKS PASSED."
echo "Cache and reference installation remain pending."
echo "No annotation performed."
