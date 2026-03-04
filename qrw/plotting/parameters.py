import numpy as np
import numpy.typing as npt
import matplotlib.pyplot as plt

from qrw._paths import PLOTS_DIR


def prob(
    thetaW: npt.NDArray[np.float64],
    thetaS: npt.NDArray[np.float64],
    phi: npt.NDArray[np.float64],
) -> npt.NDArray[np.float64]:
    """
    Probability of the coin measurement as a function of walk and state angles.

    Computes the analytic probability expression over meshgrid arrays for the
    walk angle, state angle, and relative phase.

    Parameters
    ----------
    thetaW : npt.NDArray[np.float64]
        Walk (coin) angle meshgrid array.
    thetaS : npt.NDArray[np.float64]
        State angle meshgrid array.
    phi : npt.NDArray[np.float64]
        Relative phase meshgrid array.

    Returns
    -------
    npt.NDArray[np.float64]
        Probability values over the parameter grid.
    """
    result: npt.NDArray[np.float64] = (
        np.cos(thetaW) ** 2 * np.cos(thetaS) ** 2
        + np.sin(thetaW) ** 2 * np.sin(thetaS) ** 2
        - 2 * np.cos(thetaW) * np.sin(thetaW) * np.cos(thetaS) * np.sin(thetaS) * np.cos(phi)
    )
    return result


def plot_parameters() -> None:
    """
    3D surface plot of coin measurement probability over parameter space.

    Plots the probability surface for several walk angles over a grid of state
    angles and relative phases. Saves ``plot_parameter.png`` in the plots
    directory.

    Parameters
    ----------
    None

    Returns
    -------
    None
    """
    fig = plt.figure()
    ax = fig.add_subplot(projection="3d")
    ax.set_xlabel("thetaS")
    ax.set_ylabel("phi")
    ax.set_zlabel("prob")
    thetaW = np.linspace(0, np.pi / 2, 10)
    thetas = np.linspace(0, np.pi, 100)
    phis = np.linspace(0, np.pi, 100)
    TS, PHI = np.meshgrid(thetas, phis)
    for thetaw in thetaW:
        probs = prob(thetaw, TS, PHI)
        ax.plot_surface(TS, PHI, probs)
    plt.savefig(PLOTS_DIR / f"plot_parameter.png", dpi=150)


if __name__ == "__main__":
    plot_parameters()
