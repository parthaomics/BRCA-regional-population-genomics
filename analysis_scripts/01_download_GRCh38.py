from pathlib import Path
from urllib.request import urlopen, Request
from urllib.parse import urljoin, urlparse, unquote
from html.parser import HTMLParser
import subprocess
import shutil
import gzip
import hashlib
import datetime

PROJECT = Path("/mnt/c/BRCA_October26")
OUT = PROJECT / "raw" / "GRCh38"
META = PROJECT / "metadata"

BASE = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/"
    "data_collections/1000G_2504_high_coverage/working/"
    "20220422_3202_phased_SNV_INDEL_SV/"
)

if not shutil.which("wget"):
    raise SystemExit("wget is missing. Run: sudo apt install wget")

class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            href = dict(attrs).get("href")
            if href:
                self.links.append(href)

def fetch_text(url):
    request = Request(url, headers={"User-Agent": "BRCA-research-download"})
    with urlopen(request, timeout=90) as response:
        return response.read().decode("utf-8")

def download(url, destination):
    print(f"\nDownloading: {destination.name}", flush=True)
    subprocess.run(
        ["wget", "--continue", "--tries=5", "--timeout=90",
         "-O", str(destination), url],
        check=True,
    )
    if destination.stat().st_size == 0:
        raise RuntimeError(f"Empty downloaded file: {destination}")

OUT.mkdir(parents=True, exist_ok=True)
META.mkdir(parents=True, exist_ok=True)

print("Reading the official GRCh38 release directory...", flush=True)
listing = fetch_text(BASE)
(META / "GRCh38_release_directory.html").write_text(listing)

parser = Links()
parser.feed(listing)

files = {}
for href in parser.links:
    url = urljoin(BASE, href)
    if not url.startswith(BASE):
        continue
    name = unquote(Path(urlparse(url).path).name)
    files[name] = url

selected = []
for chrom in (17, 13):
    candidates = [
        name for name in files
        if f".chr{chrom}." in name and name.endswith(".vcf.gz")
    ]
    if len(candidates) != 1:
        raise RuntimeError(
            f"Expected one chromosome {chrom} VCF; found {candidates}. "
            "Stopped without guessing a filename."
        )
    name = candidates[0]
    index = name + ".tbi"
    if index not in files:
        raise RuntimeError(f"Index missing from directory: {index}")
    selected.append((chrom, name, index))

manifest = ["chromosome\tfilename\turl"]
samples_by_chr = []

for chrom, name, index in selected:
    for filename in (name, index):
        download(files[filename], OUT / filename)
        manifest.append(f"{chrom}\t{filename}\t{files[filename]}")

    print(f"Testing chromosome {chrom} compressed-file integrity...", flush=True)
    subprocess.run(["gzip", "-t", str(OUT / name)], check=True)

    header = []
    samples = None
    reference = []

    with gzip.open(OUT / name, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                header.append(line)
                if line.startswith(("##reference=", "##assembly=")):
                    reference.append(line.strip())
                if line.startswith("#CHROM\t"):
                    samples = line.rstrip().split("\t")[9:]
            else:
                observed_chr = line.split("\t", 1)[0].removeprefix("chr")
                if observed_chr != str(chrom):
                    raise RuntimeError(f"Unexpected chromosome in {name}")
                break

    if samples is None or len(samples) != 3202:
        raise RuntimeError(f"Unexpected sample count in {name}")
    if len(set(samples)) != len(samples):
        raise RuntimeError(f"Duplicate sample IDs in {name}")

    (META / f"GRCh38_chr{chrom}_header.txt").write_text("".join(header))
    samples_by_chr.append(samples)

    print(f"Chromosome {chrom}: {len(samples)} unique samples", flush=True)
    for line in reference:
        print(line, flush=True)

if samples_by_chr[0] != samples_by_chr[1]:
    raise RuntimeError("Chromosome sample IDs or order differ")

(META / "GRCh38_download_manifest.tsv").write_text(
    "\n".join(manifest) + "\n"
)
(META / "GRCh38_download_date.txt").write_text(
    datetime.datetime.now(datetime.timezone.utc).isoformat() + "\n"
)

print("\nRecording SHA256 fingerprints...", flush=True)
checksums = []
for _, name, index in selected:
    for filename in (name, index):
        digest = hashlib.sha256()
        with (OUT / filename).open("rb") as handle:
            for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
                digest.update(chunk)
        checksums.append(f"{digest.hexdigest()}  {filename}")

(META / "GRCh38_downloaded_files.sha256").write_text(
    "\n".join(checksums) + "\n"
)

print("\nDOWNLOAD COMPLETE")
print("PASS: gzip integrity and matching 3,202 unique sample IDs.")
print("Saved original headers, source URLs, date, and local fingerprints.")
print("Next: verify reference assembly and indexes, then select samples.")
