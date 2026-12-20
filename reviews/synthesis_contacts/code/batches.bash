# reviews/synthesis_contacts/code/batches.bash
# Batch after the separate adult control M1 validation. No interprocess shared memory.
set -euo pipefail
bash execute.bash adult_sets "$PY" -u code/measure.py adult_ctrl_M2 adult_ctrl_M3 adult_mut_M1 adult_mut_M2 adult_mut_M3 &
a=$!
bash execute.bash early_ctrl "$PY" -u code/measure.py P13_ctrl_M1 P13_ctrl_M2 P13_ctrl_M3 &
b=$!
bash execute.bash early_mut "$PY" -u code/measure.py P13_mut_M1 P13_mut_M2 P13_mut_M3 &
c=$!
status=0
for p in "$a" "$b" "$c"; do
    wait "$p" || status=$?
    echo "PID $p completed. Cumulative status $status"
done
exit "$status"
