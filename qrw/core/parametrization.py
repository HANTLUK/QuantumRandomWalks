import numpy as np
import numpy.typing as npt
from numpy import linalg as la
from qiskit import quantum_info as qi


def classically_correlated_matrix(
    correlation_parameter: float,
) -> npt.NDArray[np.float64]:
    """Stochastic matrix for the classically correlated walk.

    Parameters
    ----------
    correlation_parameter : float
        Correlation parameter in [0, 1].

    Returns
    -------
    NDArray[np.float64]
        2x2 doubly-stochastic matrix parametrized by *correlation_parameter*.
    """
    corr = correlation_parameter
    return np.array([[(1+corr)/2,(1-corr)/2],[(1-corr)/2,(1+corr)/2]])

def classically_correlated_state(
    bias_parameter: float,
) -> npt.NDArray[np.float64]:
    """Initial probability state for the classically correlated walk.

    Parameters
    ----------
    bias_parameter : float
        Bias parameter in [0, 1].

    Returns
    -------
    NDArray[np.float64]
        2-element probability vector ``[bias, 1 - bias]``.
    """
    bias = bias_parameter
    return np.array([bias,1.-bias])

def unitary_param(
    theta: float, phi_1: float, phi_2: float,
) -> npt.NDArray[np.complexfloating]:
    """SU(2) coin operator in the Hopf parametrization.

    Parameters
    ----------
    theta : float
        Polar angle controlling the splitting ratio.
    phi_1 : float
        First azimuthal phase.
    phi_2 : float
        Second azimuthal phase.

    Returns
    -------
    NDArray[np.complexfloating]
        2x2 unitary matrix parametrized by the Hopf coordinates.
    """
    return np.array([[np.cos(theta)*np.exp(1.j*(phi_1+phi_2)/2),np.sin(theta)*np.exp(1.j*(phi_1 - phi_2)/2)],[-np.sin(theta)*np.exp(-1.j*(phi_1 - phi_2)/2),np.cos(theta)*np.exp(-1.j*(phi_1+phi_2)/2)]])

def unitary_theta(theta: float) -> npt.NDArray[np.complexfloating]:
    """SU(2) coin operator with only the theta Hopf parameter.

    Parameters
    ----------
    theta : float
        Polar angle controlling the splitting ratio.

    Returns
    -------
    NDArray[np.complexfloating]
        2x2 real-valued rotation matrix (special case phi_1 = phi_2 = 0).
    """
    return np.array([[np.cos(theta),np.sin(theta)],[-np.sin(theta),np.cos(theta)]])

def unitary_symmetric(theta: float) -> npt.NDArray[np.complexfloating]:
    """Coin operator that produces spatially symmetric quantum walks.

    Parameters
    ----------
    theta : float
        Angle controlling the splitting amplitudes.

    Returns
    -------
    NDArray[np.complexfloating]
        2x2 unitary with entries ``[[cos, i*sin], [i*sin, cos]]``.
    """
    return np.array([[np.cos(theta),1.j*np.sin(theta)],[1.j*np.sin(theta),np.cos(theta)]])

def psi_param(phi: float, xi: float) -> npt.NDArray[np.complexfloating]:
    """Initial coin state in the angular parametrization.

    Parameters
    ----------
    phi : float
        Angle controlling the amplitude ratio.
    xi : float
        Relative phase between the two coin components.

    Returns
    -------
    NDArray[np.complexfloating]
        2-element state vector ``[cos(phi), sin(phi) * exp(i*xi)]``.
    """
    return np.array([np.cos(phi),np.sin(phi)*np.exp(1.j*xi)])

def symmetric_initial_state(
    U: npt.NDArray[np.complexfloating],
) -> list[npt.NDArray[np.complexfloating]]:
    """Compute the two initial states that yield a symmetric walk for *U*.

    Parameters
    ----------
    U : NDArray[np.complexfloating]
        2x2 unitary coin operator.

    Returns
    -------
    list[NDArray[np.complexfloating]]
        Two-element list ``[psi_1, psi_2]`` of 2-element state vectors.
    """
    U_dagger = U.conj().T
    ARGA = np.angle(U[0][0])
    ARGC = np.angle(U[1][0])
    theta1 = (np.pi/2 + ARGC - ARGA) % (2*np.pi)
    theta2 = (3*np.pi/2 + ARGC - ARGA) % (2*np.pi)
    psi_1 = 1/np.sqrt(2) * np.array([1,np.exp(1.j*theta1)])
    psi_2 = 1/np.sqrt(2) * np.array([1,np.exp(1.j*theta2)])
    psi_1 = np.dot(U_dagger,psi_1)
    psi_2 = np.dot(U_dagger,psi_2)
    return [psi_1, psi_2]

def check_symmetric_initial_state(
    U: npt.NDArray[np.complexfloating],
) -> bool:
    """Verify that the symmetric initial states are compatible with *U*.

    Parameters
    ----------
    U : NDArray[np.complexfloating]
        2x2 unitary coin operator.

    Returns
    -------
    bool
        Always ``True``; diagnostic angles are printed to stdout.
    """
    U_dagger = U.conj().T
    Id = U_dagger @ U
    Id_T = U @ U_dagger
    psi_1,psi_2 = symmetric_initial_state(U)
    psi_1 = np.dot(U,psi_1)
    psi_2 = np.dot(U,psi_2)
    for psi in [psi_1,psi_2]:
        theta = np.angle(psi[1]/psi[0])
        ARGAC = np.angle(U[1][0]) - np.angle(U[0][0]) + np.pi/2
        print(f"Check for Args: {theta}, {ARGAC}, {ARGAC + np.pi}")
    return True

# Tests
if __name__ == "__main__":
    theta, phi_1, phi_2 = [0.5*np.pi,0.4*np.pi,0]
    U = unitary_param(theta,phi_1,phi_2)
    print("Unitary: \n",U)
    phi,xi = [0.25*np.pi,0]
    psi = psi_param(phi,xi)
    print("State: \n",psi)
    U_symm = unitary_symmetric(theta)
    psi_symm_1,psi_symm_2 = symmetric_initial_state(U_symm)
    print("Symmetric :\n",U_symm,psi_symm_1,psi_symm_2)
    check_symmetric_initial_state(U_symm)
    bias,corr = [0.5,0.7]
    matrix = classically_correlated_matrix(corr)
    print("Matrix: \n",matrix)
    state = classically_correlated_state(bias)
    print("State: \n",state)
