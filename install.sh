#!/usr/bin/env bash

#----------------------------------------
# Installs the current version of pydca from PyPI 
# or from local source if run from the pydca directory
# ---------------------------------------

MINIMUM_PYTHON_VERSION='3.9'
MINIMUM_PYTHON_VERSION_COMPARE=39

echo "Python 3 minimum version required: ${MINIMUM_PYTHON_VERSION}"

# Check for macOS and suggest libomp for OpenMP support
if [[ "$OSTYPE" == "darwin"* ]]; then
    echo "Detected macOS. For OpenMP support (multi-threaded plmDCA), install libomp:"
    echo "    brew install libomp"
    echo ""
fi

if command -v python3 &> /dev/null; then
    PYTHON_VERSION=$(python3 -c 'import sys; version=sys.version_info[:3]; print("{0}.{1}".format(*version))')
    PYTHON_VERSION_COMPARE=$(python3 -c 'import sys; version=sys.version_info[:3]; print("{0}{1}".format(*version))')
    if [ "${PYTHON_VERSION_COMPARE}" -lt "${MINIMUM_PYTHON_VERSION_COMPARE}" ]; then 
        echo "ERROR: You have older Python version: version=${PYTHON_VERSION}"
        echo "pydca requires Python 3.9 or later"
        exit 1
    else
        echo "Python 3 version found: ${PYTHON_VERSION}"
        echo 'Installing pydca...'
        
        # Check if we're in the pydca source directory
        if [ -f "pyproject.toml" ]; then
            echo "Found pyproject.toml, installing from local source..."
            pip3 install -e .
        else
            echo "Installing from PyPI..."
            pip3 install pydca
        fi
    fi
else 
    echo 'ERROR: Python 3 not found.'
    echo 'You need Python 3 version 3.9 or later to install pydca'
    exit 1
fi
