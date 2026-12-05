# Shared settings for the experiment run scripts. Source it from experiments/<name>/run.sh.
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
COMMON="$REPO/experiments/common"
TETGENFEM="$REPO/out/build/TetgenFEM"            # bash build.sh
VEGA="$COMMON/vega_unified"                      # bash experiments/common/build_vega.sh
XPBD="$REPO/build/pbd_user/bin/SceneLoaderDemo"  # see experiments/README.md
PARAMS="$REPO/TetgenFEM/parameters.txt"

# Work on a copy of the default parameter file and restore it on exit.
params_begin() { cp "$PARAMS" "$PARAMS.default"; trap 'mv -f "$PARAMS.default" "$PARAMS"' EXIT; }
# set_param key value  (edits TetgenFEM/parameters.txt in place)
set_param() { sed -i '' "s/^$1=.*/$1=$2/" "$PARAMS"; }
params_reset() { cp "$PARAMS.default" "$PARAMS"; }
# Run TetgenFEM from its own directory (it reads parameters.txt and models/ from there).
run_tetgenfem() { (cd "$REPO/TetgenFEM" && "$TETGENFEM" "$@" < /dev/null); }
need() { [ -x "$1" ] || { echo "Missing $1 ($2)"; exit 1; }; }
