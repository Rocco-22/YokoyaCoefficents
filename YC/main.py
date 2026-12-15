import subprocess
from pathlib import Path
from dataclasses import dataclass,field

import numpy as np

import YokoyaCoefficients as yc
import PlotTools as pt

################ CONSTANTS #######################################

A = 20e-3                   # RADIUS OR GEOMETRICAL SIZE IN METERS

HERE = Path(__file__).resolve().parent
EXE  = HERE / 'bin' / 'a.out'
MESHES_DIR = HERE / 'meshes'
RUNS_DIR = HERE / 'runs'
RESULTS_DIR = HERE / 'results'
DEPTHS = range(3,9)

M_STENCIL = 20

RS_ST = [(0.0,1e-3),(1e-3,0.0)] # EXLUDE rs=(0,0), it's always run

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
    loops:list
    nx:np.ndarray ; ny:np.ndarray ; ds:np.ndarray

    h:float = field(init=False)
    def __post_init__(self):
        self.h = self.x[1]-self.x[0]

@dataclass
class Run:
    mesh: Mesh = field(repr=False)
    rs: np.ndarray
    phi: np.ndarray = field(repr=False)

    dphi_dx : np.ndarray = field(init=False, repr=False)
    dphi_dy : np.ndarray = field(init=False, repr=False)
    dphi_dx_s : np.ndarray = field(init=False, repr=False)
    dphi_dy_s : np.ndarray = field(init=False, repr=False)
    D : np.ndarray = field(init=False, repr=False)

    def __post_init__(self):
        m = self.mesh
        self.dphi_dx, self.dphi_dy = yc.gradient(self.phi, m.deep, m.h)
        self.dphi_dx_s, self.dphi_dy_s = yc.ExtrapolateDerivative((self.dphi_dx,self.dphi_dy),
                                                                    m.deep, m.x, m.y, m.x_s, m.y_s,
                                                                    m.nx, m.ny, DEPTHS)
        self.D = m.nx*self.Gx_s + m.ny*self.Gy_s

    @property
    def Gx_s(self): return self.dphi_dx_s - yc.dG(self.mesh.x_s, self.mesh.y_s, self.rs)[0]
    @property
    def Gy_s(self): return self.dphi_dy_s - yc.dG(self.mesh.x_s, self.mesh.y_s, self.rs)[1]
    @property
    def dphi_dn(self): return self.mesh.nx*self.dphi_dx_s+self.mesh.ny*self.dphi_dy_s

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
    _,deep,_ = yc.NodeMasks(mat)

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

def analyze_potential(run_dir,m):
    run_dir = Path(run_dir).resolve()
    rs = np.loadtxt(run_dir / "SourceData")[:2]
    phi = yc.ReadPhi(run_dir / "PhiData")
    return Run(m,rs,phi)
    
def main():
  
    for mesh in RUNS:
        mesh_dir = MESHES_DIR / mesh

        results_dir = RESULTS_DIR / mesh
        results_dir.mkdir(parents=True,exist_ok=True)
        results = results_dir / 'results.txt'

        m = analyze_mesh(mesh_dir)
        
        # RS = (0,0)
        rs = (0,0)
        run_dir = prepare_run(mesh_dir,rs)
        solve(run_dir)
        v0 = analyze_potential(run_dir,m)
        Y_long = yc.Y_long(v0,A)

        ax = pt.plot_field(v0)
        ax.figure.savefig(results_dir / f"Field_{run_name(v0.rs)}.png")
        pt.plt.close(ax.figure)
        
        lines = [f"Y_long = {Y_long:.10f}", "xs [mm]\tys [mm]\tY_dip"]
        for rs in RUNS[mesh]:
            run_dir = prepare_run(mesh_dir,rs)
            solve(run_dir)
            v = analyze_potential(run_dir,m)
            Y_dip = yc.Y_dip(v,v0,A)

            ax = pt.plot_field(v)
            ax.figure.savefig(results_dir / f"Field_{run_name(v.rs)}.png")
            pt.plt.close(ax.figure)

            lines.append(f"{rs[0]*1e3:.3f}\t{rs[1]*1e3:.3f}\t{Y_dip:.10f}")
        results.write_text('\n'.join(lines)+'\n')

if __name__ == "__main__":
    pt.plt.matplotlib.use('Agg')
    main()