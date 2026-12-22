#!/usr/bin/env bash
# Set SRC to an absolute path to the checkout with all three commits.
set -eu
for pair in 'main c2f17fc751239c2c2480b974c4e2b80326510c7e' 'head 86ed4e55f81128d4089c7791636942680202bf31' 'old 81e4a02c3ca7251fd8e9e77efc677a8a9667675c'; do
 read -r name rev <<<"$pair"
 git -C "$SRC" worktree add --detach "$PWD/$name" "$rev"
 git -C "$name" submodule update --init external/libdivsufsort
 for flavor in v l r; do
  if [[ "$name" == old && "$flavor" != v ]];then continue;fi
  opts=()
  if [[ "$flavor" != v ]];then opts+=(-DTHIRTY_TWO=OFF);fi
  if [[ "$flavor" == r ]];then opts+=(-DRUN_LENGTH_COMPRESSION=ON);fi
  cmake -G "Unix Makefiles" -S "$name" -B "$flavor$name" -DCMAKE_BUILD_TYPE=Release "${opts[@]}"
  cmake --build "$flavor$name" -j 8 --target columba columba_build
 done
done
