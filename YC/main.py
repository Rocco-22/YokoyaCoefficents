import json
import subprocess
from pathlib import Path
from dataclasses import dataclass,field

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





@dataclass
class Mesh:
    x:np.ndarray ; y:np.ndarray ; 
    x_s:np.ndarray ; y_s:np.ndarray
    deep:np.ndarray ; deep_s:np.ndarray
    loops:np.ndarray 
    nx:np.ndarray ; ny:np.ndarray ; ds:np.ndarray

    h:float = field(init=False)
    r:np.ndarray = field(init=False)
    s:np.ndarray = field(init=False)
    n:np.ndarray = field(init=False)

    def __post_init__(self):
        self.h = self.x[1]-self.x[0]
        self.r = np.array([self.x,self.y])
        self.s = np.array([self.x_s,self.y_s])
        self.n = np.array([self.nx,self.ny])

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
    fixed,deep,near = yc.NodeMasks(mat)

    loops = yc.WallLoops(mat)
    x_s = np.zeros(len(loops[0]))
    y_s = np.zeros(len(loops[0]))
    deep_s = np.zeros(len(loops[0]),dtype=bool)

    for i,node in enumerate(loops[0]):
            x_s[i] = x[tuple(node)[1]]
            y_s[i] = y[tuple(node)[0]]
            if deep[tuple(node)]: deep_s[i] = True

    nx,ny,ds = yc.ContourField(x_s,y_s,M_STENCIL)

    return Mesh(x=x,y=y,x_s=x_s,y_s=y_s,deep=deep,
                deep_s=deep_s,loops=loops,nx=nx,ny=ny,ds=ds)
            

def analyze_potential(run_dir,m):   #h,deep,loops,nx,ny):

    rs = np.loadtxt(run_dir / "SourceData")[:2]

    
    run_dir = Path(run_dir).resolve()

    phi = yc.ReadPhi(run_dir / "PhiData")

    dphi_dx,dphi_dy = yc.gradient(phi,m.deep,m.h)
    
    phi_s = np.zeros(len(m.loops[0]))
    dphi_dx_s = np.zeros(len(m.loops[0]))
    dphi_dy_s = np.zeros(len(m.loops[0]))

    for i,node in enumerate(m.loops[0]):
        phi_s[i] = phi[tuple(node)]
        dphi_dx_s[i] = dphi_dx[tuple(node)]
        dphi_dy_s[i] = dphi_dy[tuple(node)]

    dphi_dn = m.nx*dphi_dx_s + m.ny*dphi_dy_s

    dg_gx,dg_dy=-yc.dG(m.x_s,m.y_s,rs)
    dg_dn = m.nx*dg_gx + m.ny*dg_dy

    D = dphi_dn + dg_dn

    output = {
        'phi':phi, 'phi_s':phi_s,
        'dphi_dx':dphi_dx, 'dphi_dy':dphi_dy,
        'dphi_dx_s':dphi_dx_s,'dphi_dy_s':dphi_dy_s,
        'dphi_dn':dphi_dn, 'D':D
    }
    return output

def main():

    for mesh in RUNS:
        mesh_dir = MESHES_DIR / mesh
        for rs in RUNS[mesh]:
            run_dir = main.prepare_run(mesh_dir,rs)

    return