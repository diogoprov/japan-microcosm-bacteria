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
user=${WEBIN_USER:?set WEBIN_USER, e.g. export WEBIN_USER=Webin-12345}
[ -f $jar ] || { echo "Webin-CLI not found at $jar (see docs/ena_submission.md)"; exit 1; }
read -s "pass?Webin password for $user: "; echo
extra=(); [ "$2" = "test" ] && extra=(-test)
out=data/derived/ena/webin_out; mkdir -p $out
log=data/derived/ena/webin_${mode}$([ "$2" = "test" ] && echo _test).log; : > $log
for m in data/derived/ena/manifests/*.txt; do
  s=$(basename $m .txt)
  if java -jar $jar -context reads -userName $user -password "$pass" -manifest $m \
       -outputDir $out -$mode $extra > $out/$s.log 2>&1; then
    echo "$s OK" | tee -a $log
  else
    echo "$s FAILED (see $out/$s.log)" | tee -a $log
  fi
done
echo "$(grep -c OK $log) OK, $(grep -c FAILED $log) failed; log: $log"
