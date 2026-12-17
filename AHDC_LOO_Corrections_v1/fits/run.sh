#!/bin/sh
set -eu
# Do not import the login shell's CVMFS site-packages into this venv.
unset PYTHONHOME PYTHONPATH PYTHONUSERBASE PYTHONSTARTUP PYTHONPLATLIBDIR PYTHONEXECUTABLE __PYVENV_LAUNCHER__
export PYTHONNOUSERSITE=1
unset PIP_TARGET PIP_PREFIX PIP_USER
pack_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ -n "${AHDC_FOLLOWUP_PYTHON:-}" ]; then
    study_python=$AHDC_FOLLOWUP_PYTHON
elif [ -x "$pack_dir/../../ahdc_loo_followup_python_v1_1/bin/python" ]; then
    study_python="$pack_dir/../../ahdc_loo_followup_python_v1_1/bin/python"
elif [ -x ./ahdc_t2d_v2_python/bin/python ]; then
    study_python=./ahdc_t2d_v2_python/bin/python
else
    study_python=python3
fi
exec "$study_python" -I -B "$pack_dir/driver.py" "$@"
