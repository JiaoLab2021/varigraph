#!/usr/bin/env bash
set -euo pipefail
umask 022

usage() {
    echo "Usage: ${0##*/} TAG_OR_VERSION [--output FILE]"
    echo "Example: ${0##*/} v1.1.4"
}

tag=
output=
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --output) output=${2:?Missing output path}; shift 2 ;;
        -*) usage >&2; exit 2 ;;
        *) [[ -z $tag ]] || { usage >&2; exit 2; }; tag=$1; shift ;;
    esac
done
[[ -n $tag ]] || { usage >&2; exit 2; }

repo=${VARIGRAPH_SOURCE_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)}
version=${tag#v}
if [[ ! $version =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]]; then
    usage >&2
    exit 2
fi
tag=v$version
commit=$(git -C "$repo" rev-parse --verify "refs/tags/$tag^{commit}")
program_version=$(git -C "$repo" show "$commit:include/ProgramMetadata.hpp" |
    sed -n 's/^inline constexpr const char\* version *= "\([^"]*\)";$/\1/p')
if [[ $program_version != "$version" ]]; then
    echo "Program version '$program_version' does not match tag '$tag'" >&2
    exit 1
fi
stamp=$(git -C "$repo" show -s --format=%ct "$commit")
root=varigraph-v${tag#v}-src
output=${output:-"$repo/build/$root.tar.gz"}
mkdir -p -- "$(dirname -- "$output")"
stage=$(mktemp -d -- "$(dirname -- "$output")/.varigraph-src.XXXXXXXX")
trap 'rm -rf -- "$stage"' EXIT

# Archive every tracked blob, including files marked export-ignore by htslib.
git init --bare --quiet "$stage/export.git"
mkdir -p -- "$stage/export.git/info"
echo '* -export-ignore -export-subst -text -filter -ident !eol !working-tree-encoding' > "$stage/export.git/info/attributes"

export_tree() {
    local source=$1 revision=$2 destination=$3 objects entry subpath
    objects=$(git -C "$source" rev-parse --path-format=absolute --git-path objects)
    mkdir -p -- "$destination"
    GIT_OBJECT_DIRECTORY="$objects" git --git-dir="$stage/export.git" -c tar.umask=0022 archive "$revision" |
        tar -xf - -C "$destination"

    # A gitlink records the submodule commit pinned by this release.
    git -C "$source" ls-tree -rz "$revision" |
        while IFS= read -r -d '' entry; do
            [[ $entry == '160000 commit '* ]] || continue
            subpath=${entry#*$'\t'}
            entry=${entry%%$'\t'*}
            export_tree "$source/$subpath" "${entry##* }" "$destination/$subpath"
        done
}

export_tree "$repo" "$commit" "$stage/$root"
tar --sort=name --mtime="@$stamp" --mode='g-s' --owner=0 --group=0 --numeric-owner \
    -C "$stage" -cf - "$root" | gzip -n -9 > "$stage/archive.tar.gz"
gzip -t "$stage/archive.tar.gz"

if ! ln -T -- "$stage/archive.tar.gz" "$output" 2>/dev/null; then
    cmp -s -- "$stage/archive.tar.gz" "$output" || {
        echo "Could not publish archive at $output" >&2
        exit 1
    }
fi
sha256sum -- "$output"
