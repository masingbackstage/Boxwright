#!/usr/bin/env bash
# run-pluginval.sh: validate a plugin with pluginval (https://github.com/Tracktion/pluginval) at a chosen strictness.
#
# Usage: tools/run-pluginval.sh <plugin-path> [strictness] [--skip-gui-tests]
#   plugin-path       the plugin to validate, e.g.
#                     build/plugin/plugin/Boxwright_artefacts/Release/VST3/Boxwright.vst3
#   strictness        1-10, default 5: pluginval's own default, and the minimum its help recommends for compatibility
#   --skip-gui-tests  leave out the tests that open plugin windows (for hosts without a display)
#
# Environment:
#   PLUGINVAL_OUTPUT_DIR  directory for pluginval's logs, created if missing; default: a new temporary directory
#
# pluginval is pinned by release and by the SHA-256 of its archive, so every run tests the same validator. The archive is
# downloaded into a new empty directory and checked against the pinned hash before anything is unpacked. It is unpacked into
# another new empty directory, and the binary is run by its absolute path. This script covers the Linux build only.
#
# pluginval's GUI tests need a display. With no DISPLAY set, the script runs pluginval under xvfb-run when xvfb-run is
# installed. Otherwise it says so and runs pluginval as it is, so a display failure shows up as pluginval's exit status.
set -euo pipefail

readonly PLUGINVAL_VERSION="1.0.4"
readonly PLUGINVAL_URL="https://github.com/Tracktion/pluginval/releases/download/v${PLUGINVAL_VERSION}/pluginval_Linux.zip"
readonly PLUGINVAL_SHA256="c01c49d8063965c4c2dea8324468336768f5c9139e0b1caebde14c2400b55352"

usage() {
  echo "usage: $0 <plugin-path> [strictness 1-10, default 5] [--skip-gui-tests]" >&2
}

die() {
  echo "run-pluginval: $*" >&2
  exit 2
}

skip_gui=0
args=()
for arg in "$@"; do
  case "$arg" in
    --skip-gui-tests) skip_gui=1 ;;
    -h | --help)
      usage
      exit 0
      ;;
    *) args+=("$arg") ;;
  esac
done
if (( ${#args[@]} < 1 || ${#args[@]} > 2 )); then
  usage
  exit 2
fi

[[ "$(uname -s)" == "Linux" ]] || die "this script pins the Linux pluginval build; run pluginval by hand on $(uname -s)"

plugin="${args[0]}"
strictness="${args[1]:-5}"
[[ "$strictness" =~ ^([1-9]|10)$ ]] || die "strictness must be an integer from 1 to 10, got '$strictness'"
[[ -e "$plugin" ]] || die "no plugin at '$plugin'"
plugin_dir="$(cd "$(dirname "$plugin")" && pwd -P)"
plugin_path="$plugin_dir/$(basename "$plugin")"

for tool in curl sha256sum unzip; do
  command -v "$tool" >/dev/null 2>&1 || die "'$tool' is needed to fetch pluginval"
done

download_dir="$(mktemp -d)"
unpack_dir="$(mktemp -d)"
trap 'rm -rf "$download_dir" "$unpack_dir"' EXIT
archive="$download_dir/pluginval_Linux.zip"

echo "run-pluginval: fetching pluginval ${PLUGINVAL_VERSION}"
curl --fail --location --silent --show-error --output "$archive" "$PLUGINVAL_URL" \
  || die "download failed: $PLUGINVAL_URL"

actual="$(sha256sum "$archive" | cut -d' ' -f1)"
if [[ "$actual" != "$PLUGINVAL_SHA256" ]]; then
  die "SHA-256 mismatch for $PLUGINVAL_URL: expected $PLUGINVAL_SHA256, got $actual; nothing was unpacked"
fi

unzip -q "$archive" -d "$unpack_dir"
pluginval_bin="$unpack_dir/pluginval"
[[ -x "$pluginval_bin" ]] || die "no executable pluginval in the archive"

out_dir="${PLUGINVAL_OUTPUT_DIR:-$(mktemp -d)}"
mkdir -p "$out_dir"

cmd=("$pluginval_bin" --validate "$plugin_path" --strictness-level "$strictness" --output-dir "$out_dir")
if (( skip_gui )); then
  cmd+=(--skip-gui-tests)
fi
# BW_PLUGINVAL_GDB=1 runs pluginval under gdb and prints every thread's backtrace if it crashes. A crash after
# "SUCCESS" (at unload or exit) has been seen once on CI and was not reproducible locally; this is how it gets diagnosed.
use_gdb=0
if [[ "${BW_PLUGINVAL_GDB:-0}" == "1" ]]; then
  if command -v gdb >/dev/null 2>&1; then
    use_gdb=1
    cmd=(gdb -q -batch -return-child-result -ex "set pagination off" -ex run -ex "thread apply all bt" --args "${cmd[@]}")
  else
    echo "run-pluginval: BW_PLUGINVAL_GDB=1 but gdb is not installed; running without it" >&2
  fi
fi
if [[ -z "${DISPLAY:-}" ]]; then
  if command -v xvfb-run >/dev/null 2>&1; then
    echo "run-pluginval: no DISPLAY; running pluginval under xvfb-run"
    cmd=(xvfb-run -a "${cmd[@]}")
  else
    echo "run-pluginval: no DISPLAY and no xvfb-run; the GUI tests need a display (install xvfb, or pass --skip-gui-tests)" >&2
  fi
fi

echo "run-pluginval: validating $plugin_path at strictness $strictness (logs in $out_dir)"
status=0
if (( use_gdb )); then
  log="$out_dir/pluginval-gdb.log"
  set +e
  "${cmd[@]}" 2>&1 | tee "$log"
  status=${PIPESTATUS[0]}
  set -e
  # gdb reports a crash as a stop, not as the child's exit status, so a signal in the log is the failure.
  if grep -q "received signal SIG" "$log"; then
    echo "run-pluginval: pluginval crashed; the backtraces are above"
    (( status == 0 )) && status=139
  fi
else
  "${cmd[@]}" || status=$?
fi
echo "run-pluginval: pluginval exited with status $status"
exit "$status"
