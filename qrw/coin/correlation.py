import numpy as np
import numpy.typing as npt
from qiskit import quantum_info as qi


def probs(state: npt.NDArray[np.complexfloating]) -> npt.NDArray[np.float64]:
    """
    Born probability extraction for a 2-element coin qubit state.

    Parameters
    ----------
    state : npt.NDArray[np.complexfloating]
        Complex-valued 2-element state vector [alpha, beta].

    Returns
    -------
    npt.NDArray[np.float64]
        Probability vector [|alpha|^2, |beta|^2].
    """
    return np.asarray(np.abs(state) ** 2, dtype=np.float64)


def symmetric_coin(
    U: npt.NDArray[np.complexfloating], time: int
) -> list[npt.NDArray[np.complexfloating]]:
    """
    Evolve the equal superposition state under coin unitary U for `time` steps.

    Parameters
    ----------
    U : npt.NDArray[np.complexfloating]
        2x2 unitary coin operator.
    time : int
        Number of time steps to evolve.

    Returns
    -------
    list[npt.NDArray[np.complexfloating]]
        State vectors at each time step (length = time + 1, including initial).
    """
    state = np.array([1, 1], dtype=complex) / np.sqrt(2)
    states = [state]
    for _ in range(time):
        state = U @ state
        states.append(state)
    return states


def coin_correlation(
    U: npt.NDArray[np.complexfloating], state_ind: int = 0, time: int = 20
) -> list[list[npt.NDArray[np.float64]]]:
    """
    Simulate coin measurement correlations starting from a basis state.

    Evolves the coin state under unitary ``U`` for ``time`` steps, recording
    the Born probabilities and the correlation (probability difference) at each
    step for the chosen initial basis state.

    Parameters
    ----------
    U : npt.NDArray[np.complexfloating]
        2x2 unitary coin operator.
    state_ind : int, optional
        Index of the initial basis state (0 for |0>, 1 for |1>), by default 0.
    time : int, optional
        Number of time steps to evolve, by default 20.

    Returns
    -------
    list[list[npt.NDArray[np.float64]]]
        Two-element list ``[prob_list, corr_list]`` where ``prob_list`` is a
        list of probability arrays (length ``time + 1``) and ``corr_list`` is
        a list of correlation values (length ``time``).
    """
    psi_0 = np.array([1, 0])
    psi_1 = np.array([0, 1])
    states = [psi_0, psi_1]
    state = states[state_ind]
    prob_list = []
    corr_list = []
    prob_list.append(probs(state))
    for step in range(time):
        state = U @ state
        prob_vec = probs(state)
        prob_list.append(prob_vec)
        corr_list.append((prob_vec[state_ind] - prob_vec[state_ind - 1]))
    return [prob_list, corr_list]


if __name__ == "__main__":
    for i in range(1):
        U = qi.random_unitary(2).data
        string = "\n".join([str(state) for state in symmetric_coin(U, 10)])
        print(f"{string}")
        prob_coin, corr_coin = coin_correlation(U, 0)
        string = "\n".join([str(state) for state in prob_coin])
        print(f"{string}")
        string = "\n".join([str(corr) for corr in corr_coin])
        print(f"{string}")
        prob_coin, corr_coin = coin_correlation(U, 1)
        string = "\n".join([str(state) for state in prob_coin])
        print(f"{string}")
        string = "\n".join([str(corr) for corr in corr_coin])
        print(f"{string}")
