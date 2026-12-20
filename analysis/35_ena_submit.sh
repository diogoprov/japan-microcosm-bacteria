#!/bin/zsh
# Thu Oct 22 10:27:03 2026 ------------------------------
# Submit the raw reads to ENA with Webin-CLI, one manifest per sample
# (manifests from analysis/34_ena_prepare.R; guide in docs/ena_submission.md).
# Run by the submitter, never automatically. The password is read from the
# terminal and kept only in this shell.
# Usage: zsh analysis/35_ena_submit.sh <validate|submit> [test]
#   validate       check all manifests and files, submit nothing
#   submit         validate and submit
#   test           use the ENA test service (nothing is archived)
set -e
cd "$(dirname $0)/.."
mode=${1:?validate or submit}
jar=${WEBIN_CLI_JAR:-tools/webin-cli.jar}
user=${WEBIN_USER:-Webin-77864}       # project submission account (DBP)
[ -f $jar ] || { echo "Webin-CLI not found at $jar (see docs/ena_submission.md)"; exit 1; }
read -s "WEBIN_PASS?Webin password for $user: "; echo
export WEBIN_PASS   # passed to Webin-CLI by -passwordEnv, so it never shows in the process list
extra=(); [ "$2" = "test" ] && extra=(-test)
out=data/derived/ena/webin_out; mkdir -p $out
# Note: under set -e, an assignment whose $( ) fails exits the script silently,
# so the test suffix is set with an explicit if.
suffix=""; if [ "$2" = "test" ]; then suffix="_test"; fi
log=data/derived/ena/webin_${mode}${suffix}.log; touch $log
# Resume: a sample already OK in this log is skipped, so a rerun after a failure
# never submits the same reads twice. Delete the log to force a full rerun.
for m in data/derived/ena/manifests/*.txt; do
  s=$(basename $m .txt)
  grep -qx "$s OK" $log && continue
  if java -jar $jar -context reads -userName $user -passwordEnv=WEBIN_PASS -manifest $m \
       -outputDir $out -$mode $extra > $out/$s.log 2>&1; then
    echo "$s OK" | tee -a $log
  else
    echo "$s FAILED (see $out/$s.log)" | tee -a $log
    # A wrong password fails every sample the same way: stop at the first one.
    if grep -q "authentication error" $out/$s.log; then
      echo "🔑 Webin login failed (wrong user name or password); stopping."; exit 1
    fi
  fi
done
echo "$(grep -c ' OK$' $log) OK, $(grep -c FAILED $log) failed lines; log: $log"
