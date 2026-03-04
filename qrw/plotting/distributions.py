import numpy as np
import numpy.typing as npt
import matplotlib.pyplot as plt
import io

import qrw.core.parametrization as PW
from qrw.analytics.limiting_distribution import (
    limit_distr_classical,
    limit_distr_quantum_param,
    lambda_parameter_coord,
)
from qrw._paths import DATA_DIR, PLOTS_DIR


def tab_limit_classical() -> None:
    """
    Write classical limiting distribution data to a tab-separated file.

    Computes the limiting distribution for 10 evenly spaced correlation values
    and writes the result to ``Classical_Distribution.dat`` in the data
    directory.

    Parameters
    ----------
    None

    Returns
    -------
    None
    """
    samples = 1000
    corrs = np.linspace(-1, 1, 10)
    xs = [limit_distr_classical(corr, samples)[0] for corr in corrs][0]
    limit_dists = [limit_distr_classical(corr, samples)[1] for corr in corrs]
    with io.open(DATA_DIR / "Classical_Distribution.dat", "w") as file:
        for i, x in enumerate(xs):
            file.write(str(x) + "\t" + "\t".join([str(limit_dist[i]) for limit_dist in limit_dists]) + "\n")


def tab_limit_quant() -> None:
    """
    Write quantum limiting distribution data to a tab-separated file.

    Computes the non-symmetric limiting distributions for a fixed coin angle
    and 10 initial state phases per symmetry sector (xi=0, xi=pi), then writes
    ``Quantum_Distribution.dat`` in the data directory.

    Parameters
    ----------
    None

    Returns
    -------
    None
    """
    num_phis = 10
    samples = 1000
    theta = 0.4 * np.pi
    phiss = [np.linspace(theta / 2, np.pi / 4 + theta / 2, num_phis), np.linspace(np.pi / 4 - theta / 2, (np.pi - theta) / 2, num_phis)]
    xis = [0, np.pi]
    limit_dists = [[limit_distr_quantum_param(theta, phi, xi, samples) for phi in phis] for xi, phis in zip(xis, phiss)]
    with io.open(DATA_DIR / "Quantum_Distribution.dat", "w") as file:
        file.write(str(limit_dists[0][0][0][0] - 0.000001) + "\t" + "\t".join(["0.001" for _ in range(2 * num_phis + 2)]) + "\n")
        for i in range(samples):
            file.write(str(limit_dists[0][0][0][i]) + "\t" + "\t".join(["\t".join([str(limit_dist[1][i]) for limit_dist in limit_distss]) for limit_distss in limit_dists]) + "\n")
        file.write(str(limit_dists[0][0][0][-1] + 0.000001) + "\t" + "\t".join(["0.001" for _ in range(2 * num_phis + 2)]) + "\n")


def plot_distributions() -> None:
    """
    Plot limiting distributions for a grid of coin angles and initial states.

    Sweeps over coin angles and both symmetry sectors, plotting each limiting
    distribution on a semi-log axis. Saves ``Limiting_All.png`` in the plots
    directory.

    Parameters
    ----------
    None

    Returns
    -------
    None
    """
    num_thetas = 5
    num_phis = 10
    samples = 100
    thetas = np.linspace(0, np.pi / 2, num_thetas)
    xis = [0, np.pi]
    fig, ax = plt.subplots()
    ax.set_yscale("log")
    ax.set_ylim(8 * 10**(-2), 100)
    for i, theta in enumerate(thetas):
        for xi in xis:
            if xi == 0:
                phis = np.linspace(0, theta / 2, num_phis)
            elif xi == np.pi:
                phis = np.linspace(0, np.pi / 2 - theta / 2, num_phis)
            for phi in phis:
                unitary = PW.unitary_theta(theta)
                state = PW.psi_param(phi, xi)
                x, distr = limit_distr_quantum_param(theta, phi, xi, samples)
                ax.plot(x, distr)
    plt.savefig(PLOTS_DIR / "Limiting_All.png", dpi=150)


def plot_parameters() -> None:
    """
    Plot lambda parameter curves for varying coin angles and initial states.

    Computes the lambda parameter across both symmetry sectors (xi=0, xi=pi)
    and plots curves with scatter markers at maxima and minima. Saves
    ``Plot_Parameter_Limiting.png`` in the plots directory.

    Parameters
    ----------
    None

    Returns
    -------
    None
    """
    num_thetas = 10
    samples = 100
    thetas = np.linspace(0, np.pi / 2, num_thetas)
    xis = [0, np.pi]
    fig, ax = plt.subplots()
    ax.set_ylim(-5, 5)
    for theta in thetas:
        for xi in xis:
            unitary = PW.unitary_param(theta, 0, 0)
            if xi == 0:
                phis = np.linspace(theta / 2, np.pi / 4 + theta / 2, samples)
                states = [PW.psi_param(phi, 0) for phi in phis]
                parameters = [lambda_parameter_coord(theta, phi, xi) for phi in phis]
                index_max = np.argmax(parameters)
                parameter_max = parameters[index_max]
                phi_max = phis[index_max]
                ax.scatter([phi_max], [parameter_max])
            elif xi == np.pi:
                phis = np.linspace(np.pi / 4 - theta / 2, (np.pi - theta) / 2, samples)
                states = [PW.psi_param(phi, np.pi) for phi in phis]
                parameters = [lambda_parameter_coord(theta, phi, xi) for phi in phis]
                index_min = np.argmin(parameters)
                parameter_min = parameters[index_min]
                phi_min = phis[index_min]
                ax.scatter([phi_min], [parameter_min])
            # parameters = [lambda_parameter(unitary,state) for state in states]
            ax.plot(phis, parameters)
    ax.plot(np.linspace(0, np.pi / 4, samples), np.ones(samples))
    plt.savefig(PLOTS_DIR / "Plot_Parameter_Limiting.png", dpi=150)


if __name__ == "__main__":
    plot_distributions()
    plot_parameters()
    tab_limit_classical()
    tab_limit_quant()
