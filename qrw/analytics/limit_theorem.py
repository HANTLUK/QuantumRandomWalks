import numpy as np
import numpy.typing as npt
from numpy import linalg as la
from qiskit import quantum_info as qi
import copy
from functools import reduce
import math

import qrw.core.parametrization as PW
import qrw.core.simulation as SW

def kappa(gamma: int, delta: int, n: int, k: int) -> int:
    """Combinatorial prefactor kappa from the limit-theorem derivation.

    Parameters
    ----------
    gamma : int
        First summation index.
    delta : int
        Second summation index.
    n : int
        Total number of steps.
    k : int
        Position index.

    Returns
    -------
    int
        Product of four binomial coefficients.
    """
    return math.comb(k-1,gamma-1)*math.comb(k-1,delta-1)*math.comb(n-k-1,gamma-1)*math.comb(n-k-1,delta-1)

def probs_a_new_type(
    unitary: npt.NDArray[np.complexfloating],
    psi: npt.NDArray[np.complexfloating],
    t: int,
) -> npt.NDArray[np.float64]:
    """Probability distribution from the limit-theorem closed form.

    Parameters
    ----------
    unitary : NDArray[np.complexfloating]
        2x2 unitary coin operator.
    psi : NDArray[np.complexfloating]
        2-element initial coin state.
    t : int
        Number of walk steps.

    Returns
    -------
    NDArray[np.float64]
        Probability array (only non-zero entries).
    """
    n = t
    a,b,c,d = unitary.reshape(4).tolist()
    alpha, beta = psi.tolist()
    pre = (-np.abs(b)**2/np.abs(a)**2)
    probs = np.zeros(2*n+1-n%2)
    aabcbc = a*alpha*np.conj(b)*np.conj(beta)
    acacbb = np.conj(a)*np.conj(alpha)*b*beta
    va = np.abs(a)**2
    vb = np.abs(b)**2
    vbeta = np.abs(beta)**2
    valpha = np.abs(alpha)**2
    for k in range(1,n//2+1):
        prob = 0.
        probneg = 0.
        for gamma in range(1,k+1):
            for delta in range(1,k+1):
                probsum = 0.
                probsum += (k**2*vb+(n-k)**2*va-(gamma+delta)*(n-k))*valpha
                probsum += (k**2*va+(n-k)**2*vb-(gamma+delta)*k)*vbeta
                probsum += 1/vb*(((n-k)*gamma-k*delta+n*(2*k-n)*vb)*aabcbc + (-k*gamma+(n-k)*delta+n*(2*k-n)*vb)*acacbb + gamma*delta)
                probsum *= pre**(gamma+delta)*kappa(gamma,delta,n,k)/(gamma*delta)
                prob += probsum

                probsum = 0.
                probsum += (k**2*vb+(n-k)**2*va-(gamma+delta)*k)*valpha
                probsum += (k**2*va+(n-k)**2*vb-(gamma+delta)*(n-k))*vbeta
                probsum += 1/vb*((k*gamma-(n-k)*delta-n*(2*k-n)*vb)*aabcbc + (-(n-k)*gamma+k*delta-n*(2*k-n)*vb)*acacbb + gamma*delta)
                probsum *= pre**(gamma+delta)*kappa(gamma,delta,n,k)/(gamma*delta)
                probneg += probsum

        probs[-2*k-1] = np.real(va**(n-1)*prob)
        probs[2*k] = np.real(va**(n-1)*probneg)
    probs[-1] = np.real(va**(n-1)*(vb*valpha+va*vbeta-(aabcbc+acacbb)))
    probs[0] = np.real(va**(n-1)*(va*valpha+vb*vbeta+(aabcbc+acacbb)))
    return probs[probs > 0]

def test_random(t: int) -> None:
    """Compare limit-theorem probabilities against simulation for a random unitary.

    Parameters
    ----------
    t : int
        Number of walk steps.

    Returns
    -------
    None
        Results are printed to stdout.
    """
    unitary = qi.random_unitary(2).data
    unitary /= np.sqrt(la.det(unitary))
    psi,p = PW.symmetric_initial_state(unitary)
    probs_simulation = SW.simulation_symmetric_quantum_walk(unitary,t)["probs"][-1]
    probs_limit = probs_a_new_type(unitary,psi,t)
    print(probs_simulation)
    print(probs_limit)

if __name__ == "__main__":
    t = 4
    test_random(t)
