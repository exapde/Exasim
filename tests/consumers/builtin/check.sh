#!/usr/bin/env bash
# End-to-end Newton GMRES schedule (NewtonGMRESfirst / NewtonGMRESgrowth) on the native HDG
# Newton solver. Reruns this consumer's Poisson case with GMRES capped at 2, 4, 8, ...
# iterations per Newton step. The capped run must print the schedule, keep every GMRES
# solve within its cap, take more Newton steps than the uncapped run in $1, and still
# converge to NewtonTol. Called by run-consumer-tests.sh with EXE and NP set.
set -uo pipefail
base="${1:?run directory}"
run="$base/newton-gmres-schedule"
rm -rf "$run"; mkdir -p "$run"
cp "$base"/*.txt "$base"/*.bin "$base"/*.hpp "$run"/ 2>/dev/null
rm -f "$run/run.log" "$run/check.log"
printf '\nNewtonGMRESfirst = 2;\nNewtonGMRESgrowth = 2;\n' >> "$run/pdeapp.txt"
if [ "${NP:-1}" -gt 1 ]; then
  ( cd "$run" && mpirun -np "$NP" "$EXE" pdeapp.txt > run.log 2>&1 )
else
  ( cd "$run" && "$EXE" pdeapp.txt > run.log 2>&1 )
fi || { echo "FAIL[schedule]: capped run exited nonzero"; tail -20 "$run/run.log"; exit 1; }

# Pair each printed cap with the GMRES solve that follows it.
awk '
  /GMRES iteration cap:/ { cap = $NF + 0; ncap++; caps = caps " " cap; next }
  /finished after [0-9]+ iterations/ {
    for (i = 1; i <= NF; i++) if ($i == "after") it = $(i + 1) + 0
    solves++
    if (cap > 0 && it > cap) { printf "FAIL[schedule]: GMRES took %d iterations under cap %d\n", it, cap; bad = 1 }
    cap = 0
  }
  END {
    if (ncap < 2) { print "FAIL[schedule]: fewer than two capped Newton steps printed"; bad = 1 }
    if (caps !~ /^ 2 4( |$)/) { print "FAIL[schedule]: caps were" caps ", expected 2 4 ..."; bad = 1 }
    if (!bad) printf "[schedule] caps%s; %d GMRES solves within their caps\n", caps, solves
    exit bad
  }' "$run/run.log" || exit 1

steps_capped=$(grep -c "finished after" "$run/run.log")
steps_base=$(grep -c "finished after" "$base/run.log")
if [ "$steps_capped" -le "$steps_base" ]; then
  echo "FAIL[schedule]: capped run took $steps_capped Newton steps, uncapped $steps_base"; exit 1
fi

# Converged: the last Newton update reaches NewtonTol from pdeapp.txt.
tol="$(sed -n 's/^[[:space:]]*NewtonTol[[:space:]]*=[[:space:]]*\([^;]*\);.*/\1/p' "$run/pdeapp.txt" | head -1)"
final="$(grep -o 'Updated Norm: [^ ]*' "$run/run.log" | tail -1 | awk '{print $3}')"
[ -n "$tol" ] && [ -n "$final" ] || { echo "FAIL[schedule]: no NewtonTol or Newton residual found"; exit 1; }
awk "BEGIN{exit !(($final)+0 < ($tol)+0)}" \
  || { echo "FAIL[schedule]: final Newton residual $final >= NewtonTol $tol"; exit 1; }
echo "[schedule] converged: $steps_capped Newton steps capped vs $steps_base uncapped, residual $final < $tol"
