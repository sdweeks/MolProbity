#!/bin/bash
# Installs what mpvalidate needs on a machine without CCP4 or Phenix.
#
#   install_mpvalidate.sh [folder]     default: mpvalidate_env, next to cmdline
#
# Needs only bash, curl, tar and internet access: no administrator rights, and
# nothing outside the folder is changed. Takes about 5 GB of disk. To remove
# it, delete the folder. Works on Linux and macOS.
#
# It gets, in versions that have been tested together:
#   cctbx, Python and compilers   conda-forge
#   reduce, probe                 github.com/rlabduke (compiled here)
#   reference data                github.com/rlabduke, phenix-project/geostd
set -e -o pipefail

CCTBX=2024.1
REDUCE=6749e64de95fd37bc552014c03a0ababba8a8ef3
PROBE=f3e0fadd3986d228f3b37c17f4ec20a7391daf37
ROTARAMA=76aae74c6e1f834775f8df4700c79602c6a8b9ec
CABLAM=e26bc5c7f464318794534dcc380271896e05a9a6
MON_LIB=c382734a31f6d673cf20683712f5315133406303
GEOSTD=eab607f58b6df908b248afc5ff7a2ed21df8945f
RAMA_Z=https://raw.githubusercontent.com/rlabduke/reference_data/master/Top8000/rama_z/top8000_rama_z_dict.pkl
COOT_LISTS=https://raw.githubusercontent.com/cctbx/cctbx_project/master/cootbx/validation_lists.py

here=$(cd "$(dirname "$0")" && pwd)
dir=${1:-$here/../mpvalidate_env}
if [ -e "$dir/.complete" ]; then
  echo "Already installed in $dir"; exit 0
fi
mkdir -p "$dir"; dir=$(cd "$dir" && pwd)
case "$dir" in *" "*) echo "Please choose a folder without spaces: $dir" >&2; exit 1;; esac
export MAMBA_ROOT_PREFIX="$dir/mamba"
work="$dir/build"; env="$dir/env"; mkdir -p "$work"
trap 'echo "Installation stopped. Run it again to continue; logs are in $work" >&2' ERR
get() { curl -fsSL --retry 4 "$1" -o "$2.part" && mv "$2.part" "$2"; }
# source OWNER/REPO COMMIT FOLDER: unpacks that version of a repository
source_of() {
  [ -e "$3/.unpacked" ] && return
  mkdir -p "$3"
  curl -fsSL --retry 4 "https://github.com/$1/archive/$2.tar.gz" |
    tar -xz --strip-components=1 -C "$3"
  touch "$3/.unpacked"
}

echo "1/4  cctbx $CCTBX"
case "$(uname -s)-$(uname -m)" in
  Linux-x86_64) platform=linux-64;;
  Linux-aarch64) platform=linux-aarch64;;
  Darwin-x86_64) platform=osx-64;;
  Darwin-arm64) platform=osx-arm64;;
  *) echo "Not supported: $(uname -sm)" >&2; exit 1;;
esac
mamba="$dir/micromamba"
if [ ! -x "$mamba" ]; then
  get "https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-$platform" "$mamba"
  chmod +x "$mamba"
fi
if [ ! -e "$env/.created" ]; then
  "$mamba" create -y -q -p "$env" --override-channels -c conda-forge \
    "cctbx-base=$CCTBX" six cxx-compiler c-compiler cmake make > "$work/cctbx.log" 2>&1
  touch "$env/.created"
fi
site=$("$env/bin/python" -c 'import site; print(site.getsitepackages()[0])')

echo "2/4  reference data (the largest download)"
data="$site/chem_data"; mkdir -p "$data/rama_z" "$site/cootbx"
source_of rlabduke/rotarama_data $ROTARAMA "$data/rotarama_data"
source_of rlabduke/cablam_data $CABLAM "$data/cablam_data"
source_of rlabduke/mon_lib $MON_LIB "$data/mon_lib"
source_of phenix-project/geostd $GEOSTD "$data/geostd"
[ -e "$data/rama_z/top8000_rama_z_dict.pkl" ] ||
  get "$RAMA_Z" "$data/rama_z/top8000_rama_z_dict.pkl"
[ -e "$site/cootbx/validation_lists.py" ] ||
  get "$COOT_LISTS" "$site/cootbx/validation_lists.py"

echo "3/4  reduce and probe"
share="$env/share/cctbx"
source_of rlabduke/reduce $REDUCE "$work/reduce"
source_of rlabduke/probe $PROBE "$work/probe"
for program in reduce probe; do
  mkdir -p "$share/$program/exe"
  if [ ! -x "$share/$program/exe/$program" ]; then
    "$mamba" run -p "$env" cmake -S "$work/$program" -B "$work/$program-build" \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_POLICY_VERSION_MINIMUM=3.5 > "$work/$program.log" 2>&1
    "$mamba" run -p "$env" cmake --build "$work/$program-build" -j 2 >> "$work/$program.log" 2>&1
    built=$(find "$work/$program-build" -type f -name "$program" -perm -u+x | head -1)
    cp "$built" "$share/$program/exe/$program"
  fi
done
cp "$work/reduce/reduce_wwPDB_het_dict.txt" "$share/reduce/"
for name in molprobity phenix; do
  cat > "$env/bin/$name.probe" <<END
#!/bin/sh
exec "$share/probe/exe/probe" "\$@"
END
  # This version of reduce ends with 255 after removing hydrogens, although it
  # has worked. cctbx would take that for a crash.
  cat > "$env/bin/$name.reduce" <<END
#!/bin/sh
REDUCE_HET_DICT="$share/reduce/reduce_wwPDB_het_dict.txt"
export REDUCE_HET_DICT
"$share/reduce/exe/reduce" "\$@"
status=\$?
if [ \$status -eq 255 ]; then
  for option in "\$@"; do
    case "\$option" in -trim|-Trim|-TRIM) status=0;; esac
  done
fi
exit \$status
END
  chmod +x "$env/bin/$name.probe" "$env/bin/$name.reduce"
done

echo "4/4  preparing the reference data, and checking"
(export PATH="$env/bin:$PATH"
 mmtbx.rebuild_rotarama_cache > "$work/cache.log" 2>&1
 mmtbx.rebuild_cablam_cache >> "$work/cache.log" 2>&1)
mkdir -p "$work/check"
MPVALIDATE_ENV="$env" "$here/mpvalidate" "$here/../test/pdbtestfiles/1UBQ.pdb" \
  outdir="$work/check" > "$work/check.log" 2>&1
grep -q "Clashscore" "$work/check.log"

trap - ERR
rm -rf "$work" "$dir/mamba/pkgs"
touch "$dir/.complete"
echo "Done. Run: $here/mpvalidate model.pdb data.mtz"
[ "$dir" = "$(cd "$here/.." && pwd)/mpvalidate_env" ] ||
  echo "First set: export MPVALIDATE_ENV=$env"
