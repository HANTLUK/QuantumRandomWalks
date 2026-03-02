import numpy as np
from qiskit import quantum_info as qi


def probs(state: np.ndarray) -> np.ndarray:
    """
    Born probability extraction for a 2-element coin qubit state.

    Parameters
    ----------
    state : np.ndarray
        Complex-valued 2-element state vector [alpha, beta].

    Returns
    -------
    np.ndarray
        Probability vector [|alpha|^2, |beta|^2].
    """
    return np.abs(state) ** 2


def symmetric_coin(U: np.ndarray, time: int) -> list:
    """
    Evolve the equal superposition state under coin unitary U for `time` steps.

    Parameters
    ----------
    U : np.ndarray
        2x2 unitary coin operator.
    time : int
        Number of time steps to evolve.

    Returns
    -------
    list of np.ndarray
        State vectors at each time step (length = time + 1, including initial).
    """
    state = np.array([1, 1], dtype=complex) / np.sqrt(2)
    states = [state]
    for _ in range(time):
        state = U @ state
        states.append(state)
    return states


def coin_correlation(U: np.ndarray, state_ind: int = 0, time: int = 20):
    """
    Simulates the correlation of the quantum coin for (0,1) or (1,0) m
    """
    psi_0 = np.array([1,0])
    psi_1 = np.array([0,1])
    states = [psi_0,psi_1]
    state = states[state_ind]
    prob_list = []
    corr_list = []
    prob_list.append(probs(state))
    for step in range(time):
        state = U @ state
        prob_vec = probs(state)
        prob_list.append(prob_vec)
        corr_list.append((prob_vec[state_ind] - prob_vec[state_ind-1]))
    return [prob_list,corr_list]

if __name__ == "__main__":
    for i in range(1):
        U = qi.random_unitary(2).data
        string = "\n".join([str(state) for state in symmetric_coin(U,10)])
        print(f"{string}")
        prob_coin, corr_coin = coin_correlation(U,0)
        string = "\n".join([str(state) for state in prob_coin])
        print(f"{string}")
        string = "\n".join([str(corr) for corr in corr_coin])
        print(f"{string}")
        prob_coin, corr_coin = coin_correlation(U,1)
        string = "\n".join([str(state) for state in prob_coin])
        print(f"{string}")
        string = "\n".join([str(corr) for corr in corr_coin])
        print(f"{string}")
