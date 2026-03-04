import numpy as np
import numpy.typing as npt
import matplotlib.pyplot as plt

from qrw._paths import PLOTS_DIR


def parameters(alpha: float, kz: float, theta: float) -> list[list]:
    """
    Compute Bloch-sphere coordinates for the two symmetric coin unitaries.

    Given the overall phase, z-component, and state phase, computes the
    (kx, ky, kz) Bloch vectors for the two unitaries satisfying
    U = cos(alpha) I + i sin(alpha) (k_x sigma_x + k_y sigma_y + k_z sigma_z).

    Parameters
    ----------
    alpha : float
        Overall phase of the unitary decomposition.
    kz : float
        z-component of the Bloch vector.
    theta : float
        Phase of the initial state.

    Returns
    -------
    list[list]
        Two-element list ``[[alpha, array([kx1, ky1, kz])],
        [alpha, array([kx2, ky2, kz])]]`` giving the Bloch-sphere
        decomposition for each of the two symmetric unitaries.
    """
    absXY = 1. - kz**2
    phaseA = np.arctan2(np.cos(alpha), kz * np.sin(alpha))
    phaseC1 = (np.pi / 2 + phaseA + theta) % (2 * np.pi)
    phaseC2 = (3 * np.pi / 2 + phaseA + theta) % (2 * np.pi)
    X1 = absXY * np.sin(phaseC1)
    X2 = absXY * np.sin(phaseC2)
    Y1 = -absXY * np.cos(phaseC1)
    Y2 = -absXY * np.cos(phaseC2)
    return [[alpha, np.array([X1, Y1, kz])], [alpha, np.array([X2, Y2, kz])]]


def plot_symmetry_parameters() -> None:
    """
    3D plot of symmetric coin Bloch-vector trajectories over kz for several state phases.

    Sweeps the z-component kz in [-1, 1] and plots the resulting (kx, ky, kz)
    curves for both symmetric unitaries at each state phase. Saves
    ``Condition_theta.png`` in the plots directory.

    Parameters
    ----------
    None

    Returns
    -------
    None
    """
    alphas = np.linspace(0, np.pi / 2, 10)
    thetas = np.linspace(0, np.pi, 10)
    alpha = 0.0
    theta = 0.3
    kzs = np.linspace(-1, 1, 100)
    fig = plt.figure()
    ax = fig.add_subplot(projection="3d")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("z")
    for theta in thetas:
        params = [parameters(alpha, kz, theta) for kz in kzs]
        x1 = [param[0][1][0] for param in params]
        y1 = [param[0][1][1] for param in params]
        x2 = [param[1][1][0] for param in params]
        y2 = [param[1][1][1] for param in params]
        ax.plot(x1, y1, kzs, color='#F33333')
        ax.plot(x2, y2, kzs, color='#33F333')
    plt.savefig(PLOTS_DIR / f"Condition_theta.png", dpi=150)


if __name__ == "__main__":
    plot_symmetry_parameters()
