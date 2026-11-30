#!/bin/bash
#FreeCAD path
export FREECADPATH=${FREECADPATH:-/path/to/FreeCAD/bin} # FreeCAD's bin folder; set FREECADPATH or edit this line

main_LOD3_file=$1 #eddychanged $

PYTHONPATH=${LODPATH} PATH=$PATH:${FREECADPATH} freecadcmd $main_LOD3_file $@

#From terminal, being inside src folder, activate environment and run in terminal as:  
#./LOD3.sh ../examples/p2_LOD3_00_School_main_LOD3.py
