#!/bin/bash
# start a virtual environment and call a python module
# usage: ./runVirenvPythonModule module.py
source "$(dirname "$0")/../env_chopchop/bin/activate"
$1
deactivate