import json
import subprocess
from pathlib import Path

import numpy as np

import YokoyaCoefficients as yc

############### CONSTANTS #######################################

GEOM = "circular"           # GEOMETRY OF THE RUNGEOMT
A = 20e-3                   # RADIUS OR GEOMETRICAL SIZE IN METERS
H = 
RS_LIST = [()]              # LIST WITH OFFSETS TO BE COMPUTED  IN METERS

HERE = Path(__file__).resolve().parent
EXE  = HERE.parent / 'bin' / 'a.out'
MESHES = HERE / 'meshes'
RUNS = HERE / 'runs'
RESULTS = HERE / 'results.csv'

MESH_FILES = ["Gitterfuellung", "EpsData", "ChargeData"]



def run_name(rs):
    xs,ys = rs[0]+0.0,rs[1]=0.0
    return f'rs_{xs*1e3:+.3f}_{ys*1e3:+.3f}'

def prepare_run(mesh_dir,rs):
    xs,ys = rs[0]+0.0,rs[1]=0.0
    mesh_dir = Path(mesh_dir).resolve()

    run_dir = RUNS / run_name(rs)
    run_dir.mkdir(parents=True,exist_ok=True)

    for name in MESH_FILES:
        src = mesh_dir / name
    
