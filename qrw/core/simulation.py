import numpy as np
import numpy.typing as npt
from numpy import linalg as la
from qiskit import quantum_info as qi
import copy
from functools import reduce
from typing import Callable, Any

import qrw.core.parametrization as PW


# projections
ZERO_PROJ: npt.NDArray[np.float64] = np.array([[1, 0], [0, 0]])
ONE_PROJ: npt.NDArray[np.float64] = np.array([[0, 0], [0, 1]])

def can_vector(dim: int, i: int) -> npt.NDArray[np.float64]:
    """Canonical basis vector with a single 1 at position *i*.

    Parameters
    ----------
    dim : int
        Dimension of the vector.
    i : int
        Index of the non-zero entry.

    Returns
    -------
    NDArray[np.float64]
        1-D array of length *dim* with ``result[i] = 1``.
    """
    result = np.zeros(dim)
    result[i] = 1
    return result

def can_matrix(dim: int, i: int, j: int) -> npt.NDArray[np.float64]:
    """Canonical basis matrix with a single 1 at position (*i*, *j*).

    Parameters
    ----------
    dim : int
        Side length of the square matrix.
    i : int
        Row index of the non-zero entry.
    j : int
        Column index of the non-zero entry.

    Returns
    -------
    NDArray[np.float64]
        *dim* x *dim* matrix with ``result[i, j] = 1``.
    """
    result = np.zeros((dim, dim))
    result[i, j] = 1
    return result

def probs_classical(
    vec: npt.NDArray[np.complexfloating],
) -> npt.NDArray[np.float64]:
    """Position probabilities for the classically correlated walk.

    Sums the absolute values of the two coin components at each site
    (classical L1 norm, not Born rule).

    Parameters
    ----------
    vec : NDArray[np.complexfloating]
        Full state vector of length ``2 * n_sites``.

    Returns
    -------
    NDArray[np.float64]
        Probability array of length *n_sites*.
    """
    main_dim = len(vec) // 2
    return np.array([np.abs(vec[i]) + np.abs(vec[main_dim + i]) for i in range(main_dim)])

def probs_quantum(
    vec: npt.NDArray[np.complexfloating],
) -> npt.NDArray[np.float64]:
    """Position probabilities for the quantum walk via the Born rule.

    Sums the squared absolute values of the two coin components at each site.

    Parameters
    ----------
    vec : NDArray[np.complexfloating]
        Full state vector of length ``2 * n_sites``.

    Returns
    -------
    NDArray[np.float64]
        Probability array of length *n_sites*.
    """
    main_dim = len(vec) // 2
    return np.array([np.abs(vec[i]) ** 2 + np.abs(vec[main_dim + i])**2 for i in range(main_dim)])

def states(
    vec: npt.NDArray[np.complexfloating],
) -> npt.NDArray[np.complexfloating]:
    """Reshape the full state vector into per-site coin states.

    Parameters
    ----------
    vec : NDArray[np.complexfloating]
        Full state vector of length ``2 * n_sites``.

    Returns
    -------
    NDArray[np.complexfloating]
        Array of shape ``(n_sites, 2)`` with the coin state at each site.
    """
    main_dim = len(vec) // 2
    return np.array([[vec[i],vec[main_dim+i]] for i in range(main_dim)])

def simulation_symmetric_quantum_walk(
    unitary: npt.NDArray[np.complexfloating],
    time: int,
    animation: bool = False,
) -> dict[str, Any]:
    """Simulate a symmetric quantum walk with unitary *U*.

    Uses the first symmetric initial state returned by
    ``parametrization.symmetric_initial_state``.

    Parameters
    ----------
    unitary : NDArray[np.complexfloating]
        2x2 unitary coin operator.
    time : int
        Number of walk steps.
    animation : bool, optional
        If ``True``, keep zero-probability sites for animation frames.

    Returns
    -------
    dict[str, Any]
        Dictionary with keys ``"states"``, ``"probs"``, ``"variance"``.
    """
    psi_1,psi_2 = PW.symmetric_initial_state(unitary)
    return simulation_walk(unitary,psi_1,time,animation=animation)

def simulation_classically_correlated_walk(
    correlation: float,
    bias: float,
    time: int,
    animation: bool = False,
) -> dict[str, Any]:
    """Simulate a classically correlated random walk.

    Parameters
    ----------
    correlation : float
        Correlation parameter in [0, 1].
    bias : float
        Bias parameter in [0, 1].
    time : int
        Number of walk steps.
    animation : bool, optional
        If ``True``, keep zero-probability sites for animation frames.

    Returns
    -------
    dict[str, Any]
        Dictionary with keys ``"states"``, ``"probs"``, ``"variance"``.
    """
    initial_state: npt.NDArray[np.complexfloating] = PW.classically_correlated_state(bias).astype(complex)
    walk_matrix: npt.NDArray[np.complexfloating] = PW.classically_correlated_matrix(correlation).astype(complex)
    return simulation_walk(walk_matrix,initial_state,time,probs_classical,animation=animation)

def simulation_walk(
    walk_matrix: npt.NDArray[np.complexfloating],
    initial_state: npt.NDArray[np.complexfloating],
    time: int,
    probabilities: Callable[[npt.NDArray[np.complexfloating]], npt.NDArray[np.float64]] = probs_quantum,
    animation: bool = False,
) -> dict[str, Any]:
    """Simulate a discrete-time walk on a cycle graph.

    Builds the full shift-coin operator and iterates it *time* steps,
    collecting probability distributions and standard deviations.

    Parameters
    ----------
    walk_matrix : NDArray[np.complexfloating]
        2x2 coin / walk matrix (unitary for quantum, stochastic for classical).
    initial_state : NDArray[np.complexfloating]
        2-element initial coin state.
    time : int
        Number of walk steps.
    probabilities : Callable[[NDArray[np.complexfloating]], NDArray[np.float64]], optional
        Function mapping a full state vector to a position-probability array.
        Defaults to ``probs_quantum``.
    animation : bool, optional
        If ``True``, keep zero-probability sites for animation frames.

    Returns
    -------
    dict[str, Any]
        Dictionary with keys:
        - ``"states"`` -- list of per-site coin-state arrays,
        - ``"probs"``  -- list of probability arrays,
        - ``"variance"`` -- NDArray of standard deviations at each step.
    """
    n = 2*time + 1

    state_list = []
    probs_list = []
    var_list = []

    def state_probs(
        state_vec: npt.NDArray[np.complexfloating],
        prob: npt.NDArray[np.float64],
    ) -> list[npt.NDArray]:
        """Filter or keep zero-probability sites depending on *animation*.

        Parameters
        ----------
        state_vec : NDArray[np.complexfloating]
            Per-site coin states.
        prob : NDArray[np.float64]
            Position probabilities.

        Returns
        -------
        list[NDArray]
            Two-element list ``[state_vec, prob]``, possibly filtered.
        """
        if not animation:
            state_vec = np.array(state_vec[prob > 0])
            prob = np.array(prob[prob>0])
        else:
            prob = np.array(prob)
            state_vec = np.array(state_vec)
        return [state_vec,prob]

    walker = reduce(np.add,[np.kron(ZERO_PROJ, can_matrix(n,(i-1)%n,i)) + np.kron(ONE_PROJ,can_matrix(n,(i+1)%n,i)) for i in range(n)]) @ np.kron(walk_matrix,np.eye(n))
    state = np.kron(initial_state,can_vector(n,n // 2))

    state_vec = states(state)
    prob = probabilities(state)
    variance = np.sqrt(np.sum(prob*np.square(np.arange(0,n,1)-n//2)))
    state_vec,prob = state_probs(state_vec,prob)

    probs_list.append(prob)
    state_list.append(state_vec)
    var_list.append(variance)

    for step in range(time):
        state = walker @ state

        state_vec = states(state)
        prob = probabilities(state)
        variance = np.sqrt(np.sum(prob*np.square(np.arange(0,n,1)-n//2)))
        state_vec,prob = state_probs(state_vec,prob)

        probs_list.append(prob)
        state_list.append(state_vec)
        var_list.append(variance)

    variance_array: npt.NDArray[np.float64] = np.array(var_list)
    return {"states":state_list,"probs":probs_list,"variance":variance_array}

if __name__ == "__main__":
    t = 5

    # Quantum Walk
    theta, phi_1, phi_2 = [0.2*np.pi,0.4*np.pi,0]
    phi,xi = [0.25*np.pi,0]
    unitary = PW.unitary_param(theta,phi_1,phi_2)
    psi = PW.psi_param(phi,xi)
    walk_quantum = simulation_walk(unitary,psi,t)
    print("Variance Quantum: \n",walk_quantum["variance"])

    # Symmetric Walk
    unitary = PW.unitary_symmetric(theta)
    walk_symmetric = simulation_symmetric_quantum_walk(unitary,t)
    print("States Symmetric: \n",walk_symmetric["states"])

    # Classical Walk
    bias,corr = [0.5,0.7]
    walk_classical = simulation_classically_correlated_walk(corr,bias,t)
    print("Probs Classical: \n",walk_classical["probs"])
