#!/bin/sh
set -eu
case "$0" in
    */*) here=${0%/*} ;;
    *) here=. ;;
esac
if [ ! -x "$here/rill" ]; then
    "$here/build.sh"
fi
exec "$here/rill" "$@"
