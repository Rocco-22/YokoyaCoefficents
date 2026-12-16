import numpy as np
import matplotlib.pyplot as plt

def mask_field(v):
    Ex = np.ma.array(-v.dphi_dx,mask=v.mesh.deep)
    Ey = np.ma.array(-v.dphi_dy,mask=v.mesh.deep)
    return np.ma.array(v.phi,mask=v.mesh.deep),[Ex,Ey]

def plot_field(v,ax=None):

    P,E = mask_field(v)
    if ax is None: fig,ax = plt.subplots(figsize=(7,5))
    
    ax.plot(v.mesh.x_s*1e3,v.mesh.y_s*1e3,'k-')
    ax.contour(v.mesh.x*1e3,v.mesh.y*1e3,P,20, colors='black',linewidths=0.5)
    ax.streamplot(v.mesh.x*1e3,v.mesh.y*1e3,E[0],E[1],density=0.6, color='b', linewidth=0.7,broken_streamlines=False,arrowstyle='-')
    ax.set_xlabel('x [mm]') ; ax.set_ylabel('y [mm]')
    ax.set_title(rf'$\phi$, $\vec E \qquad r_s = ({v.rs[0]*1e3:.2f},{v.rs[1]*1e3:.2f})$')
    ax.set_aspect('equal')
    return ax

