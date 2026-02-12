import numpy as np
from scipy.special import ive
from object import GeneratedMatrix, GeneratedVector


def a_d(kappa, dim):
    '''
    Return A_p(kappa), which appears in the equation of von Mises-Fisher distribution.

    Input:
        kappa: Concentration paramter
        dim: Dimension of the real vector

    Output:
        value: A_p(kappa)
    '''
    return ive(dim/2, kappa) / ive(dim/2-1, kappa)


def expectation(matrix: GeneratedMatrix, vectors: GeneratedVector, quantum: bool=False) -> np.ndarray:
    matrix, vectors = matrix.to_array(), vectors.cover().to_array()
    return np.array([np.dot(np.conjugate(vectors[i]), np.dot(matrix, vectors[i])).real for i in range(len(vectors))])


def success_prob(matrix: GeneratedMatrix, vectors: GeneratedVector, approx: bool=False):
    expectation_list = expectation(matrix, vectors)
    if approx and len(vectors.to_list()) == 1:
        trials = np.random.rand(100)
        return len(list(filter(lambda x: x <= 0.5 * (1 + expectation_list[0]), trials))) / 100
    else:
        return 0.5 * (1 + expectation_list)
