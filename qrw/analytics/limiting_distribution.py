import numpy as np
from numpy import linalg as la

import qrw.core.parametrization as PW


def limit_distr_classical(corr: float, samples):
    """
    Classical Limiting distribution
    Args:
        corr: correlation
        x: range
    Returns:
        p(x)
    """
    x = np.linspace(-10,10,samples)
    sigma = np.sqrt((1+corr)/(1-corr))
    return [x,1/np.sqrt(2*np.pi*sigma**2)*np.exp(-x**2/2/sigma**2)]

def lambda_parameter(unitary: np.ndarray, psi: np.ndarray):
    """
    Lambda Parameter for arbitrary unitary and state
    Args:
        unitary: unitary
        state: state
    Returns:
        lambda
    """
    a,b,c,d = unitary.reshape(4).tolist()
    alpha,beta = psi.tolist()
    return np.real(np.abs(a)**2 - np.abs(b)**2 + (alpha*a*np.conj(b*beta) + np.conj(a*alpha)*b*beta)/np.abs(a)**2)

def lambda_parameter_coord(theta, phi, xi):
    """
    Lambda Parameter for arbitrary unitary and state
    Args:
        theta: theta
        phi: phi
        xi: xi
    Returns:
        lambda
    """
    return np.cos(phi)**2 - np.sin(phi)**2 + 2*np.tan(theta)*np.cos(phi)*np.sin(phi)*np.cos(xi)

def limit_distr_quantum(unitary: np.ndarray, psi: np.ndarray, samples = 100):
    """
    Limiting distribution for arbitrary unitary and state
    Args:
        unitary: unitary
        state: state
        samples: number of samples in x range
    Returns:
        p(x)
    """
    a = np.abs(unitary[0][0])
    x = np.linspace(-a+0.00001,a-0.00001,samples)
    lamb = lambda_parameter(unitary,psi)
    return [x,(np.sqrt(1-a**2)*(1-lamb*x))/np.pi*(1-x**2)/np.sqrt(a**2-x**2)]

def limit_distr_quantum_param(theta, phi, xi, samples = 100):
    """
    Limiting distribution for arbitrary unitary and state
    Args:
        theta: theta
        phi: phi
        xi: xi
        samples: number of samples in x range
    Returns:
        p(x)
    """
    a = np.cos(theta)
    x = np.linspace(-a+0.00001,a-0.00001,samples)
    lamb = lambda_parameter_coord(theta,phi,xi)
    return [x,(np.sqrt(1-a**2)*(1-lamb*x))/np.pi*(1-x**2)/np.sqrt(a**2-x**2)]
