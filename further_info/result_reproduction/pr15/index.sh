#!/usr/bin/env bash
set -eu
f=$1; key=$2; shift 2
opts=()
if [ "$f" != r ]; then opts=(-s 4); fi
/usr/bin/time -v "$f"main/columba_build -r "$f$key" -f "$@" "${opts[@]}" >"$f$key.indexlog" 2>&1 || { tail -38 "$f$key.indexlog"; exit 1; }
echo "$f$key" done
