#!/usr/bin/env bash
# Install an offline VEP launcher for AAVC on Linux with local Docker.
set -euo pipefail

usage() {
    cat <<'HELP'
Usage: bash scripts/install_vep_for_aavc.sh [--prefix DIR] [--dry-run]

Install VEP 114.2 with the human GRCh38 release-114 cache and FASTA.
Requires local Docker access, an internet connection and space for the
downloads and unpacked data. Run this as the user who runs AAVC.

  --prefix DIR   Put ensembl-vep/vep and .vep/ under DIR (default $HOME)
  --dry-run      Print the planned paths without writing or downloading
  --help         Show this message

Keep a working installation. If a launcher or partial cache already
exists, use a new prefix. This script never deletes an existing install.
HELP
}

fail() { printf '%s\n' "$*" >&2; exit 1; }
image=ensemblorg/ensembl-vep:release_114.2
prefix=$HOME
preview=0
while (($#)); do
    case "$1" in
        --prefix) [[ -n ${2:-} ]] || fail 'Expected a directory after --prefix'
                  prefix=$2; shift 2 ;;
        --dry-run) preview=1; shift ;;
        --help|-h) usage; exit 0 ;;
        *) fail "Unknown argument $1. Use --help." ;;
    esac
done

prefix=$(realpath -m -- "$prefix")
[[ "$prefix" != *:* ]] || fail 'Docker volume paths cannot contain a colon.'
cache=$prefix/.vep
launcher=$prefix/ensembl-vep/vep
release=homo_sapiens/114_GRCh38
fasta=Homo_sapiens.GRCh38.dna.toplevel.fa.gz
printf 'Image     %s\nCache     %s\nLauncher  %s\n' "$image" "$cache/$release" "$launcher"
((preview == 0)) || exit 0
[[ ! -e $launcher && ! -L $launcher ]] || fail "Keeping $launcher. Use a new --prefix for a separate install."

complete_cache() {
    [[ -s $1/$release/info.txt && -s $1/$release/$fasta ]]
}
if [[ -e $cache/$release || -L $cache/$release ]]; then
    complete_cache "$cache" || fail "Incomplete cache at $cache/$release. Choose a new --prefix."
fi

docker info >/dev/null || fail 'Check that the local Docker daemon is running and accessible.'
docker pull "$image"
mkdir -p "$cache/homo_sapiens" "${launcher%/*}"
work=$(mktemp -d "$cache/.aavc-vep.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
data=$cache
if ! complete_cache "$cache"; then
    data=$work/data
    mkdir "$data"
    docker run --rm --user "$(id -u):$(id -g)" --env HOME=/tmp \
        --volume "$data:/data" "$image" INSTALL.pl \
        --AUTO cf --SPECIES homo_sapiens --ASSEMBLY GRCh38 \
        --CACHE_VERSION 114 --CACHEDIR /data --NO_UPDATE --NO_TEST
    complete_cache "$data" || fail 'The installer did not create both cache metadata and FASTA.'
fi

# Embed the installed image ID so the launcher hash records the local image.
image_id=$(docker image inspect --format '{{.Id}}' "$image")
[[ $image_id =~ ^sha256:[a-f0-9]{64}$ ]] || fail 'Cannot determine the installed image ID.'
printf '#!/usr/bin/env bash\nset -euo pipefail\nimage=%s\n' "$image_id" > "$work/vep"
cat >> "$work/vep" <<'LAUNCHER'
# Translate the four host paths AAVC passes to VEP. Extra options are passed
# verbatim, so any plugin paths must already exist inside the container.
args=()
mounts=()
while (($#)); do
    case "$1" in
        --dir_cache|--fasta|--input_file|--output_file|-i|-o)
            option=$1
            path=$(realpath -m -- "${2:?Missing path for $option}")
            [[ $path != *:* ]] || { echo 'Unsupported colon in volume path' >&2; exit 2; }
            case "$option" in
                --dir_cache)
                    [[ -d $path ]] || { echo "Cache missing at $path" >&2; exit 2; }
                    mounts+=(--volume "$path:/data:ro")
                    target=/data ;;
                --fasta)
                    [[ -f $path ]] || { echo "FASTA missing at $path" >&2; exit 2; }
                    mounts+=(--volume "${path%/*}:/fasta:ro")
                    target=/fasta/${path##*/} ;;
                --input_file|-i)
                    [[ -f $path ]] || { echo "Input missing at $path" >&2; exit 2; }
                    mounts+=(--volume "$path:/input/${path##*/}:ro")
                    target=/input/${path##*/} ;;
                --output_file|-o)
                    mounts+=(--volume "${path%/*}:/output")
                    target=/output/${path##*/} ;;
            esac
            args+=("$option" "$target")
            shift 2 ;;
        *) args+=("$1"); shift ;;
    esac
done
exec docker run --rm --init --network none --user "$(id -u):$(id -g)" \
    --env HOME=/tmp "${mounts[@]}" "$image" vep "${args[@]}"
LAUNCHER
chmod +x "$work/vep"

# Use the new launcher and AAVC's Ensembl input format before publishing.
mkdir "$work/test"
printf '7\t140753336\t140753336\tA/T\t+\taavc_0\n' > "$work/test/input.txt"
"$work/vep" --input_file "$work/test/input.txt" --format ensembl \
    --output_file "$work/test/out.vcf" --vcf --no_stats --offline --cache \
    --species homo_sapiens --assembly GRCh38 --dir_cache "$data" \
    --fasta "$data/$release/$fasta" --hgvs --canonical --mane_select --symbol \
    --numbers --pick_allele_gene --pick_order rank,mane_select,canonical,tsl,biotype,ccds,length
grep -q '^##INFO=<ID=CSQ,' "$work/test/out.vcf" &&
    grep -q '^[^#].*CSQ=.*ENST' "$work/test/out.vcf" || fail 'VEP annotation test failed.'

if [[ $data != "$cache" ]]; then
    mv -nT -- "$data/$release" "$cache/$release"
    [[ ! -e $data/$release ]] || fail 'Another installation created the cache. Check it before continuing.'
fi
# The cache and launcher directories can be on different filesystems.
(set -C; cat "$work/vep" > "$launcher")
chmod +x "$launcher"
printf 'VEP test passed. Use these AAVC run options\n'
printf '  --vep-path %q --vep-cache-dir %q --fasta %q --vep-version 114.2\n' \
    "$launcher" "$cache" "$cache/$release/$fasta"
