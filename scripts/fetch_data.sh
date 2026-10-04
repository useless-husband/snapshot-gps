#!/bin/sh
# Download the public data used by the real-data run and check SHA-256 sums.
# Everything goes into ./data (git-ignored). Nothing is ever uploaded.
#
#   1. GNSS-SDR sample recording, CTTC rooftop, 2013-04-04 (1.1 GB archive,
#      1.6 GB of 16-bit IQ at 4 MS/s). Distributed by the GNSS-SDR project.
#   2. IGS broadcast ephemeris file of that day (to cross-check decoding).
#   3. IGS final precise orbits of that day (to measure broadcast orbit error).
set -eu
cd "$(dirname "$0")/.."
mkdir -p data
cd data

sha() {
  if command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

get() { # url file sha256
  if [ -f "$2" ] && [ "$(sha "$2")" = "$3" ]; then
    echo "ok       $2 (already here, checksum matches)"
    return 0
  fi
  echo "fetching $2"
  curl -L --fail --retry 3 --connect-timeout 30 -o "$2.part" "$1"
  got=$(sha "$2.part")
  if [ "$got" != "$3" ]; then
    echo "checksum mismatch for $2: got $got, expected $3" >&2
    rm -f "$2.part"
    return 1
  fi
  mv "$2.part" "$2"
  echo "ok       $2"
}

ARCHIVE=2013_04_04_GNSS_SIGNAL_at_CTTC_SPAIN
get "https://sourceforge.net/projects/gnss-sdr/files/data/$ARCHIVE.tar.gz/download" \
    "$ARCHIVE.tar.gz" d5b926aefe7462ca4211bcae2129591a810fa4960a214f35d056a883aa2af3ff
if [ ! -f "$ARCHIVE/$ARCHIVE.dat" ]; then
  echo "unpacking $ARCHIVE.tar.gz"
  tar xzf "$ARCHIVE.tar.gz"
fi

get "https://igs.bkg.bund.de/root_ftp/IGS/BRDC/2013/094/brdc0940.13n.Z" \
    brdc0940.13n.Z 23a8d17d075a274728080db50a7be4c38261264df07930fc88f719c448017a1f
get "https://igs.bkg.bund.de/root_ftp/IGS/products/orbits/1734/igs17344.sp3.Z" \
    igs17344.sp3.Z ddf131f299b1cadba7aee128cf1b76a7c22b060d029afd5ddbac4130bb46e483
# .Z is Unix compress; gzip can read it on both macOS and Linux
[ -f brdc0940.13n ] || gzip -dc < brdc0940.13n.Z > brdc0940.13n
[ -f igs17344.sp3 ] || gzip -dc < igs17344.sp3.Z > igs17344.sp3
echo "data ready in ./data"
