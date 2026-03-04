import numpy as np
import numpy.typing as npt
import io
import matplotlib.pyplot as plt

import qrw.analytics.limit_theorem as LT
import qrw.core.parametrization as PW
import qrw.core.simulation as SW
from qrw._paths import DATA_DIR, PLOTS_DIR


def walk_variance(theta: float, time: int) -> npt.NDArray[np.float64]:
    """
    Compute variance of a symmetric quantum walk at given coin angle.

    Parameters
    ----------
    theta : float
        Coin angle parameterizing the symmetric unitary.
    time : int
        Number of time steps to simulate.

    Returns
    -------
    npt.NDArray[np.float64]
        Variance array of length ``time + 1`` (including initial step).
    """
    result: npt.NDArray[np.float64] = SW.simulation_symmetric_quantum_walk(PW.unitary_symmetric(theta), time)["variance"]
    return result


# Quantum
def plot_variance_quantum(
    angles: npt.NDArray[np.float64], time: int = 20, name: str = ""
) -> None:
    """
    Plot quantum walk variance on a log-log scale for several coin angles.

    Saves the figure to ``Walk_Variance{name}.png`` in the plots directory.

    Parameters
    ----------
    angles : npt.NDArray[np.float64]
        Array of coin angles to sweep over.
    time : int, optional
        Number of time steps, by default 20.
    name : str, optional
        Suffix appended to the output filename, by default "".

    Returns
    -------
    None
    """
    fig = plt.figure()
    ax = fig.add_subplot()
    ax.set_xlabel("t")
    ax.set_ylabel("Var")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim((10**(-1), time))
    t = np.arange(1, time + 1, 1)
    for angle in angles:
        variances = walk_variance(angle, time)
        ax.plot(t, variances[1:], c=str(0.7 * np.abs(np.cos(angle))))
        ax.plot(t, np.sqrt(1 - np.sin(angle)) * t, c=str(0.7 * np.abs(np.cos(angle))))
    plt.savefig(PLOTS_DIR / f"Walk_Variance{name}.png", dpi=150)


def tab_variance_quantum(
    angles: npt.NDArray[np.float64], time: int = 20
) -> None:
    """
    Write quantum walk variance data to a tab-separated file.

    Outputs ``Variances_Quantum.dat`` in the data directory, with one row per
    time step and one column per angle.

    Parameters
    ----------
    angles : npt.NDArray[np.float64]
        Array of coin angles to compute variances for.
    time : int, optional
        Number of time steps, by default 20.

    Returns
    -------
    None
    """
    ts = np.arange(1, time + 1, 1)
    variances = [walk_variance(angle, time) for angle in angles]
    with io.open(DATA_DIR / "Variances_Quantum.dat", "w") as file:
        for i, t in enumerate(ts):
            file.write(str(t) + "\t" + "\t".join([str(variance[i]) for variance in variances]) + "\n")


def correlated_variance(corr: float, bias: float, time: int) -> npt.NDArray[np.float64]:
    """
    Compute variance of a classically correlated random walk.

    Parameters
    ----------
    corr : float
        Correlation parameter in [-1, 1].
    bias : float
        Bias of the coin flip in [0, 1].
    time : int
        Number of time steps to simulate.

    Returns
    -------
    npt.NDArray[np.float64]
        Variance array of length ``time + 1`` (including initial step).
    """
    result: npt.NDArray[np.float64] = SW.simulation_classically_correlated_walk(corr, bias, time)["variance"]
    return result


# Classical
def plot_variance_classical(
    corrs: npt.NDArray[np.float64], bias: float = 0.5, time: int = 20, name: str = ""
) -> None:
    """
    Plot classical correlated walk variance on a log-log scale for several correlations.

    Saves the figure to ``Correlated_Variance_{name}.png`` in the plots directory.

    Parameters
    ----------
    corrs : npt.NDArray[np.float64]
        Array of correlation values to sweep over.
    bias : float, optional
        Bias of the coin flip, by default 0.5.
    time : int, optional
        Number of time steps, by default 20.
    name : str, optional
        Suffix appended to the output filename, by default "".

    Returns
    -------
    None
    """
    fig = plt.figure()
    ax = fig.add_subplot()
    ax.set_xlabel("t")
    ax.set_ylabel("Var")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim((10**(-1), time))
    t = np.arange(1, time + 1, 1)
    for corr in corrs:
        variances = correlated_variance(corr, bias, time)
        ax.plot(t, variances[1:], c=str(0.7 * np.abs(corr)))
        ax.plot(t, np.sqrt((1 + corr) / (1 - corr)) * np.sqrt(t), c=str(0.7 * np.abs(corr)))
    plt.savefig(PLOTS_DIR / f"Correlated_Variance_{name}.png", dpi=150)
    plt.close()


def tab_variance_classical(
    corrs: list[float] | npt.NDArray[np.float64], bias: float = 0.5, time: int = 20
) -> None:
    """
    Write classical correlated walk variance data to tab-separated files.

    Outputs ``Correlated_Variance.dat`` (simulation data) and
    ``Correlated_Variance_ext.dat`` (analytic approximations) in the data
    directory.

    Parameters
    ----------
    corrs : list[float] | npt.NDArray[np.float64]
        Sequence of correlation values.
    bias : float, optional
        Bias of the coin flip, by default 0.5.
    time : int, optional
        Number of time steps, by default 20.

    Returns
    -------
    None
    """
    ts = np.arange(1, time + 1, 1)
    variances = [correlated_variance(corr, bias, time) for corr in corrs]
    with io.open(DATA_DIR / "Correlated_Variance.dat", "w") as file:
        for i, t in enumerate(ts):
            file.write(str(t) + "\t" + "\t".join([str(variance[i] + 10**(-10)) for variance in variances]) + "\n")
    with io.open(DATA_DIR / "Correlated_Variance_ext.dat", "w") as file:
        for i, t in enumerate(ts):
            file.write(str(t) + "\t" + "\t".join([str(np.sqrt((1 + corr) / (1 - corr)) * np.sqrt(t)) for corr in corrs]) + "\n")


def plot_probs(
    t: int = 10, val: int = 1, theta: float = 0.1 * np.pi, name: str = ""
) -> None:
    """
    Plot rescaled probability distribution as a 3D scatter over state parameter space.

    Saves the figure to ``plot_probs_{name}.png`` in the plots directory.

    Parameters
    ----------
    t : int, optional
        Number of time steps, by default 10.
    val : int, optional
        Index of the probability vector component to plot, by default 1.
    theta : float, optional
        Coin angle, by default ``0.1 * pi``.
    name : str, optional
        Suffix appended to the output filename, by default "".

    Returns
    -------
    None
    """
    fig = plt.figure()
    ax = fig.add_subplot(projection="3d")
    thgamma = np.linspace(0, 0.25 * np.pi, 100)
    phi = np.linspace(0, 0.5 * np.pi, 100)
    TH, PHI = np.meshgrid(thgamma, phi)
    ax.set_xlabel("phi")
    ax.set_ylabel("th")
    ax.set_zlabel("prob")
    ax.set_ylim([0, 0.25 * np.pi])
    ax.set_xlim([0, 0.5 * np.pi])
    prob = np.array([[np.cos(theta)**(-2 * (t - 1)) * LT.probs_a_new_type(PW.unitary_theta(theta), PW.psi_param(thgamma, phi), t)[val] for thgamma, phi in zip(thgammas, phis)] for thgammas, phis in zip(TH, PHI)])
    ax.scatter(PHI, TH, prob)
    plt.savefig(PLOTS_DIR / f"plot_probs_{name}.png", dpi=150)


def plot_entropies(t: int = 10, theta: float = 0.1 * np.pi, name: str = "") -> None:
    """
    Plot entropy of the probability distribution as a 3D scatter over state parameter space.

    Saves the figure to ``plot_entropies_{name}.png`` in the plots directory.

    Parameters
    ----------
    t : int, optional
        Number of time steps, by default 10.
    theta : float, optional
        Coin angle, by default ``0.1 * pi``.
    name : str, optional
        Suffix appended to the output filename, by default "".

    Returns
    -------
    None
    """
    fig = plt.figure()
    ax = fig.add_subplot(projection="3d")
    thgamma = np.linspace(0, 0.25 * np.pi, 100)
    phi = np.linspace(0, 0.5 * np.pi, 100)
    TH, PHI = np.meshgrid(thgamma, phi)
    ax.set_xlabel("phi")
    ax.set_ylabel("th")
    ax.set_zlabel("entropy")
    ax.set_ylim([0, 0.25 * np.pi])
    ax.set_xlim([0, 0.5 * np.pi])

    def entropy(probs: npt.NDArray[np.float64]) -> float:
        """Compute Shannon entropy of a probability vector, ignoring zero entries."""
        probs = probs[probs > 0]
        return float(-np.sum(np.log(probs) * np.array(probs)))

    entropies = np.array([[entropy(LT.probs_a_new_type(PW.unitary_theta(theta), PW.psi_param(thgamma, phi), t)) for thgamma, phi in zip(thgammas, phis)] for thgammas, phis in zip(TH, PHI)])
    ax.scatter(PHI, TH, entropies)
    plt.savefig(PLOTS_DIR / f"plot_entropies_{name}.png", dpi=150)


if __name__ == "__main__":
    t = 150
    angles = np.pi / 2 * (-np.exp(-3 * np.linspace(0, 1, 20)) + (1 + np.exp(-3)))
    plot_variance_quantum(angles, t)
    tab_variance_quantum(angles, t)

    n = 20
    bias = 0.5
    correlations = np.linspace(-1, 1, n)
    plot_variance_classical(correlations, bias, t)
    tab_variance_classical(correlations, bias, t)
