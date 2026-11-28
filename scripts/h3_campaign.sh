#!/usr/bin/env bash
# H + H2 in a field: un-aug-cc-pVDZ FCI searches, then dynamics and spin at the saddles.
set -uo pipefail
cd "$(dirname "$0")/.."
export PATH="$HOME/.local/bin:$HOME/.cargo/bin:$PATH"
export SWARM_MEM_MAX=12G RAYON_NUM_THREADS=${RAYON_NUM_THREADS:-10}
BIN=target/release/h3_barrier
BASIS=un-aug-cc-pvdz
run() { # name args...
  local name=$1; shift
  if grep -q '^JSON ' "h3/$name.out" 2>/dev/null; then return 0; fi
  echo "[$(date -Is)] start $name" >> h3/campaign.log
  swarm-build $BIN "$@" > "h3/$name.out" 2> "h3/$name.err"
  echo "[$(date -Is)] done  $name rc=$?" >> h3/campaign.log
}
FIELDS="${FIELDS:-0.0 0.2 0.5 1.0 0.1}"
for b in $FIELDS; do
  run "reactants_b$b" reactants $BASIS $b
  run "saddle_b${b}_sym0" saddle $BASIS $b 0 sym
  if [ "$b" != "0.0" ]; then run "saddle_b${b}_sym90" saddle $BASIS $b 90 sym; fi
done
for b in $FIELDS; do
  [ "$b" = "0.0" ] && continue
  run "saddle_b${b}_free45" saddle $BASIS $b 45 free
  run "saddle_b${b}_frozen45" saddle $BASIS $b 45 frozen
done
for b in $FIELDS; do
  for s in sym0 sym90 free45; do
    [ -f "h3/saddle_b${b}_$s.out" ] || continue
    run "dynamics_b${b}_$s" dynamics $BASIS "h3/saddle_b${b}_$s.out"
  done
  for s in sym0 free45; do
    [ -f "h3/saddle_b${b}_$s.out" ] || continue
    run "spin_b${b}_$s" spin $BASIS "h3/saddle_b${b}_$s.out"
  done
done
echo "[$(date -Is)] campaign finished" >> h3/campaign.log
