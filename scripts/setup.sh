#!/bin/sh
# Create the local environment without changing the user's default Python.
set -eu
cd "$(dirname "$0")/.."
requirements=${1:-requirements.txt}
venv_python=.venv/bin/python

supported_python() {
    "$1" -I -c 'import sys
sys.exit(0 if sys.implementation.name == "cpython" and
         (3, 11) <= sys.version_info[:2] <= (3, 14) else 1)' 2>/dev/null
}

if [ -e .venv ] || [ -L .venv ]; then
    if [ -L .venv ] || [ ! -f .venv/pyvenv.cfg ] || [ ! -x "$venv_python" ]; then
        echo "Cannot use the existing .venv. Move it aside and run make setup again." >&2
        exit 1
    fi
    if ! supported_python "$venv_python"; then
        version=$("$venv_python" -V 2>&1 || echo "unknown Python")
        echo "Found $version in .venv. The pinned packages need CPython 3.11 through 3.14." >&2
        echo "Deactivate this environment if active, move .venv aside and retry. See Install in README.md." >&2
        exit 1
    fi
else
    selected=
    for candidate in python3.14 /opt/homebrew/opt/python@3.14/bin/python3.14 \
                     /usr/local/opt/python@3.14/bin/python3.14 python3.13 python3.12 python3.11 python3; do
        if command -v "$candidate" >/dev/null 2>&1 && supported_python "$candidate"; then
            selected=$candidate
            break
        fi
    done
    if [ -z "$selected" ]; then
        echo "Install CPython 3.11 through 3.14 with venv support and retry. Python 3.14 is recommended." >&2
        echo "On macOS with Homebrew, run brew install python@3.14." >&2
        exit 1
    fi
    echo "Creating .venv with $("$selected" -V)"
    if ! "$selected" -I -m venv .venv; then
        echo "Could not create .venv. Check that $selected has venv and ensurepip support." >&2
        exit 1
    fi
fi

echo "Installing $requirements with $("$venv_python" -V)"
if ! "$venv_python" -m pip --require-virtualenv install --only-binary=:all: -r "$requirements"; then
    echo "Installation stopped. Check the pip message above. If a wheel is missing, see Install in README.md." >&2
    exit 1
fi
"$venv_python" -m pip check
echo "Ready. Make will use .venv/bin/python automatically."
if ! command -v latex >/dev/null 2>&1; then
    echo "Figures require LaTeX. To try the tables without it, run make INVENTORY-SUMMARY.tex."
fi
