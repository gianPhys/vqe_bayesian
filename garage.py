# Comment on the approximated data
'''
260207
This file is generated to obtain the theoretical data of current strategies.
Equations to determine the parameter are:
    infidelity = 0.1
    delta = 0.1
    m = kappa / 4
    n_iter = log(dim) * (dim/2 - 1)**2 / infidelity
    n_a = 5(d-1) / (kappa^2 * infidelity^2) * ln(1/delta)
'''
'''
260209
This file is generated to obtain the theoretical data of current strategies.
Equations to determine the parameter are:
    infidelity = 0.1
    delta = 0.1
    m = kappa*(success prob.) * (sqrt(<W^2>)-<W>) / (<W^2>-<W>^2)
    n_iter = [log(infidelity) - log(epsilon_0^2)] / log(alpha^2)   (epsilon_0=(d-1)/d for random case)
    n_a = 4(d-1) / (kappa^2 * infidelity^2) * ln(1/delta)
    
Additionally, it will be used to compare to the strategy:
    n_a = (n_i-n_f)/(kappa_i-kappa_f) kappa + (kappa_i*n_f - kappa_f*n_i)/(kappa_i-kappa_f).
'''
'''
260209-2
This file is generated to compare the new strategy for n_a to the existing strategy:
    n_a = (n_i-n_f)/(kappa_i-kappa_f) kappa + (kappa_i*n_f - kappa_f*n_i)/(kappa_i-kappa_f)
    
Equations to determine the parameter are:
    kappa_init = 5
    infidelity = 0.1
    delta = 0.1
    m = kappa*(success prob.) * (sqrt(<W^2>)-<W>) / (<W^2>-<W>^2)
    n_iter = [log(infidelity) - log(epsilon_0^2)] / log(alpha^2)   (epsilon_0=(d-1)/d for random case)
'''