#!/bin/sh
# Isolated reporting/CCDB environment; never changes the shared native runtime.
set -eu
# Do not import the login shell's CVMFS site-packages into this venv.
unset PYTHONHOME PYTHONPATH PYTHONUSERBASE PYTHONSTARTUP PYTHONPLATLIBDIR PYTHONEXECUTABLE __PYVENV_LAUNCHER__
export PYTHONNOUSERSITE=1
unset PIP_TARGET PIP_PREFIX PIP_USER
pack_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
run_root=$(CDPATH= cd -- "$pack_dir/../.." && pwd)
env_dir="$pack_dir/../ahdc_loo_followup_python_v1_1"
if [ -n "${AHDC_FOLLOWUP_BASE_PYTHON:-}" ]; then
    base_python=$AHDC_FOLLOWUP_BASE_PYTHON
elif [ -x "$run_root/ahdc_t2d_v2_python/bin/python" ] && "$run_root/ahdc_t2d_v2_python/bin/python" -I -c 'import sys; sys.exit(0 if sys.version_info[:2]==(3,9) else 1)'; then
    base_python="$run_root/ahdc_t2d_v2_python/bin/python"
elif [ -x /usr/bin/python3 ] && /usr/bin/python3 -I -c 'import sys; sys.exit(0 if sys.version_info[:2]==(3,9) else 1)'; then
    base_python=/usr/bin/python3
elif command -v python3.9 >/dev/null 2>&1; then
    base_python=python3.9
else
    base_python=python3
fi
"$base_python" -I -c 'import sys; assert sys.version_info[:2] == (3,9), "The unchanged official CCDB v1 client requires Python 3.9 here. Set AHDC_FOLLOWUP_BASE_PYTHON to a Python 3.9 interpreter."; print("Base Python:",sys.executable,sys.version)'
if [ ! -e "$env_dir" ]; then
    "$base_python" -I -m venv "$env_dir"
fi
"$env_dir/bin/python" -I -c 'import sys; assert sys.version_info[:2] == (3,9), "The existing isolated environment is not Python 3.9; use a new study directory rather than changing a shared environment."'
"$env_dir/bin/python" -I -c 'import sys, pathlib; assert sys.prefix != sys.base_prefix and pathlib.Path(sys.prefix).resolve()==pathlib.Path(sys.argv[1]).resolve(), "Expected a private virtual environment"' "$env_dir"
if ! "$env_dir/bin/python" -I -m pip --version; then
    "$env_dir/bin/python" -I -m ensurepip --upgrade
fi
"$env_dir/bin/python" -I -c 'import sys,pip,pathlib; assert pathlib.Path(pip.__file__).resolve().is_relative_to(pathlib.Path(sys.prefix).resolve()), pip.__file__'
"$env_dir/bin/python" -I -m pip install --disable-pip-version-check -r "$pack_dir/requirements.txt"
"$env_dir/bin/python" -B -I -c 'import sys; sys.path.insert(0,sys.argv[1]); import ccdb,numpy,matplotlib,sqlalchemy,greenlet,pathlib; assert all(pathlib.Path(m.__file__).resolve().is_relative_to(pathlib.Path(sys.prefix).resolve()) for m in (numpy,matplotlib,sqlalchemy,greenlet)); print("Official CCDB client:",ccdb.__file__); print("NumPy",numpy.__version__,"Matplotlib",matplotlib.__version__,"SQLAlchemy",sqlalchemy.__version__)' "$pack_dir/vendor"
echo "Python setup complete. No reconstruction was started."
