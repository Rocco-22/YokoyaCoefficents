import json
import subprocess
from pathlib import Path

import numpy as np

import YokoyaCoefficients as yc

################ CONSTANTS #######################################

A = 20e-3                   # RADIUS OR GEOMETRICAL SIZE IN METERS

HERE = Path(__file__).resolve().parent
EXE  = HERE.parent / 'bin' / 'a.out'
MESHES_DIR = HERE / 'meshes'
RUNS_DIR = HERE / 'runs'
RESULTS = HERE / 'results.csv'

M_STENCIL = 20

RS_ST = [(0.0,0.0),(0.0,1e-3),(1e-3,0.0)]

RUNS = {
    "circ20_50": RS_ST,
    "circ20_70": RS_ST
}

MESH_FILES = ["Gitterfuellung", "EpsData", "ChargeData"]



def run_name(rs):
    xs,ys = rs[0]+0.0,rs[1]+0.0
    return f'rs_{xs*1e3:+.3f}_{ys*1e3:+.3f}'

def prepare_run(mesh_dir, rs):
    """Crea la carpeta de corrida, linkea los archivos de malla y escribe
    SourceData. Devuelve la ruta (Path) de la carpeta."""
    mesh_dir = Path(mesh_dir).resolve()
    xs, ys = rs[0] + 0.0, rs[1] + 0.0

    run_dir = RUNS_DIR / mesh_dir.name / run_name((xs, ys))
    run_dir.mkdir(parents=True, exist_ok=True)

    # 1. Symlinks a los archivos de la malla
    for name in MESH_FILES:
        src = mesh_dir / name
        dst = run_dir / name
        if not src.exists():
            raise FileNotFoundError(f"Falta {src}")
        if dst.is_symlink() or dst.exists():
            continue                      # ya estaba
        dst.symlink_to(src)

    # 2. SourceData: solo se escribe si cambió
    text = f"{xs:.10e} {ys:.10e}\n"
    source = run_dir / "SourceData"
    if not source.exists() or source.read_text() != text:
        source.write_text(text)

    return run_dir

def solve(run_dir):
    
    run_dir = Path(run_dir).resolve()
    source = run_dir / "SourceData"
    out = run_dir / "PhiData"

    if not out.exists() or out.stat().st_mtime < source.stat().st_mtime:
        subprocess.run([str(EXE)], cwd=run_dir, check=True)
        (run_dir / "Material.mtv").unlink(missing_ok=True)
        (run_dir / "Potential.mtv").unlink(missing_ok=True)


def analyze_mesh(mesh_dir):

    mesh_dir = Path(mesh_dir).resolve()
    x,y,mat = yc.ReadGrid(mesh_dir / "Gitterfuellung", mesh_dir / "EpsData")
    x,y = x[:-1],y[:-1]
    h = x[1]-x[0]
    fixed,deep,near = yc.NodeMasks(mat)

    loops = yc.WallLoops(mat)
    x_boundary = np.zeros(len(loops[0]))
    y_boundary = np.zeros(len(loops[0]))
    deep_boundary = np.zeros(len(loops[0]),dtype=bool)

    for i,node in enumerate(loops[0]):
            x_boundary[i] = x[tuple(node)[1]]
            y_boundary[i] = y[tuple(node)[0]]
            if deep[tuple(node)]: deep_boundary[i] = True

    nx,ny,ds = yc.ContourField(x_boundary,y_boundary,M_STENCIL)

    variables = {
        'x':x, 'y':y, 'h':h,
        'fixed':fixed, 'deep':deep, 'near':near,
        'loops':loops, 
        'x_boundary':x_boundary, 'y_boundary':y_boundary,
        'deep_boundary':deep_boundary, 
        'nx':nx, 'ny':ny,
        'ds':ds
    }
    return variables
            

def analyze_potential(run_dir,v):   #h,deep,loops,nx,ny):

    h = v['h']; deep = v['deep']; loops = v['loops']; nx = v['nx']; ny = v['ny']

    run_dir = Path(run_dir).resolve()

    phi = yc.ReadPhi(run_dir / "PhiData")

    dphi_dx,dphi_dy = yc.gradient(phi,deep,h)
    
    phi_boundary = np.zeros(len(loops[0]))
    dphi_dx_boundary = np.zeros(len(loops[0]))
    dphi_dy_boundary = np.zeros(len(loops[0]))

    for i,node in enumerate(loops[0]):
        phi_boundary[i] = phi[tuple(node)]
        dphi_dx_boundary[i] = dphi_dx[tuple(node)]
        dphi_dy_boundary[i] = dphi_dy[tuple(node)]

    dphi_dn = nx*dphi_dx_boundary + ny*dphi_dy_boundary

    #dg_gx,dg_dy=-yc.dG(x_boundary,y_boundary,rs)
    #dg_dn = nx*dg_gx + ny*dg_dy

    D = dphi_dn #+ dg_dn

    variables = {
        'phi':phi, 'phi_boundary':phi_boundary,
        'dphi_dx':dphi_dx, 'dphi_dy':dphi_dy,
        'dphi_dx_boundary':dphi_dx_boundary,'dphi_dy_boundary':dphi_dy_boundary,
        'dphi_dn':dphi_dn
    }

    return variables

def main():

    for mesh in RUNS:
        mesh_dir = MESHES_DIR / mesh
        for rs in main.RUNS[mesh]:
            run_dir = main.prepare_run(mesh_dir,rs)

    return