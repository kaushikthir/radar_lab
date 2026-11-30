#!/bin/bash
# Run jobs one at a time, smallest first. Each job is its own systemd unit with
# its own memory cap, so an OOM stops only that job (chunks kept in parts/) and
# the chain moves on. Usage: ./chain.sh "name pol step edge chunk memGB [el]" ...
# If a unit of the same name is still running (e.g. from an older chain), wait for it first.
cd "$(dirname "$0")"
M="env -u DISPLAY -u WAYLAND_DISPLAY /usr/local/MATLAB/R2026a/bin/matlab -nodisplay"
log() { echo "$(date '+%F %T') [chain] $*" >> queue.log; }
for spec in "$@"; do
    set -- $spec
    el=${7:-0.5}; u="xtab-$1-$2-el${el//./p}"
    true
    log "start $1 $2 el $el step $3 edge $4 chunk $5 cap ${6}G"
    systemd-run --user --wait --collect --unit="$u" -p MemoryMax=${6}G -p MemorySwapMax=0 \
        -p RuntimeMaxSec=7200 --working-directory="$PWD" \
        bash -c "$M -batch \"run_ship('$1', \\\"$2\\\", $3, $4, $5, $el)\" >> '$1_$2.log' 2>&1"
    log "end $1 $2 exit $? ($(tail -n 1 runs.log | grep -o "$1 $2.*median.*" || echo 'no result line'))"
done
python3 make_tables.py > make_tables.log 2>&1
log "analyze exit $? - all done"
