#!/bin/bash
# Runs all unit tests of the authors. JOBS: parallel tests. The tests are only
# registered in build/test, because enable_testing() is called there.
set -u
cd "${TEST_DIR:-/opt/mind-fcl/build/test}" || exit 2
log=$(mktemp)
ctest -j "${JOBS:-3}" --timeout 1500 --output-on-failure -O "$log"
status=$?
if [ "$status" -eq 0 ] && grep -q "100% tests passed" "$log"; then
  echo "[tests] RESULT: PASS"
else
  echo "[tests] RESULT: FAIL"
  exit 1
fi
