import numpy as np
import numpy.typing as npt
from numpy import linalg as la

import qrw.core.parametrization as PW


def limit_distr_classical(
    corr: float, samples: int,
) -> list[npt.NDArray[np.float64]]:
    """Gaussian limiting distribution for the classically correlated walk.

    Parameters
    ----------
    corr : float
        Correlation parameter.
    samples : int
        Number of sample points in the x range.

    Returns
    -------
    list[NDArray[np.float64]]
        Two-element list ``[x_array, probability_density_array]``.
    """
    x = np.linspace(-10,10,samples)
    sigma = np.sqrt((1+corr)/(1-corr))
    return [x,1/np.sqrt(2*np.pi*sigma**2)*np.exp(-x**2/2/sigma**2)]

def lambda_parameter(
    unitary: npt.NDArray[np.complexfloating],
    psi: npt.NDArray[np.complexfloating],
) -> float:
    """Asymmetry parameter lambda for arbitrary unitary and state.

    Parameters
    ----------
    unitary : NDArray[np.complexfloating]
        2x2 unitary coin operator.
    psi : NDArray[np.complexfloating]
        2-element initial coin state.

    Returns
    -------
    float
        Real-valued lambda parameter controlling the distribution skew.
    """
    a,b,c,d = unitary.reshape(4).tolist()
    alpha,beta = psi.tolist()
    return float(np.real(np.abs(a)**2 - np.abs(b)**2 + (alpha*a*np.conj(b*beta) + np.conj(a*alpha)*b*beta)/np.abs(a)**2))

def lambda_parameter_coord(
    theta: float, phi: float, xi: float,
) -> float:
    """Asymmetry parameter lambda in the angular parametrization.

    Parameters
    ----------
    theta : float
        Coin angle (Hopf polar parameter).
    phi : float
        State amplitude angle.
    xi : float
        State relative phase.

    Returns
    -------
    float
        Real-valued lambda parameter.
    """
    return float(np.cos(phi)**2 - np.sin(phi)**2 + 2*np.tan(theta)*np.cos(phi)*np.sin(phi)*np.cos(xi))

def limit_distr_quantum(
    unitary: npt.NDArray[np.complexfloating],
    psi: npt.NDArray[np.complexfloating],
    samples: int = 100,
) -> list[npt.NDArray[np.float64]]:
    """Quantum limiting distribution for arbitrary unitary and state.

    Parameters
    ----------
    unitary : NDArray[np.complexfloating]
        2x2 unitary coin operator.
    psi : NDArray[np.complexfloating]
        2-element initial coin state.
    samples : int, optional
        Number of sample points in the x range.

    Returns
    -------
    list[NDArray[np.float64]]
        Two-element list ``[x_array, probability_density_array]``.
    """
    a = np.abs(unitary[0][0])
    x = np.linspace(-a+0.00001,a-0.00001,samples)
    lamb = lambda_parameter(unitary,psi)
    return [x,(np.sqrt(1-a**2)*(1-lamb*x))/np.pi*(1-x**2)/np.sqrt(a**2-x**2)]

def limit_distr_quantum_param(
    theta: float, phi: float, xi: float, samples: int = 100,
) -> list[npt.NDArray[np.float64]]:
    """Quantum limiting distribution in the angular parametrization.

    Parameters
    ----------
    theta : float
        Coin angle (Hopf polar parameter).
    phi : float
        State amplitude angle.
    xi : float
        State relative phase.
    samples : int, optional
        Number of sample points in the x range.

    Returns
    -------
    list[NDArray[np.float64]]
        Two-element list ``[x_array, probability_density_array]``.
    """
    a = np.cos(theta)
    x = np.linspace(-a+0.00001,a-0.00001,samples)
    lamb = lambda_parameter_coord(theta,phi,xi)
    return [x,(np.sqrt(1-a**2)*(1-lamb*x))/np.pi*(1-x**2)/np.sqrt(a**2-x**2)]
