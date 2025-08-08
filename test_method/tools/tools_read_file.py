import numpy as np
from scipy.linalg import eigvals


def data_average(data, max_iter):
    '''
    Return the averaged data of the given type of data when the number of iteration of each file is different each other.

    Input:
        data: Desired data that we want to get the average
        max_iter: Maximum number of iterations among the data

    Output:
        average_list: Averaged data
    '''
    
    ith_iter_data = []
    for i in range(max_iter):
        ith_iter_data.append([])
    for i in range(max_iter):
        for j in range(len(data)):
            try:
                ith_iter_data[i].append(data[j][i])
            except IndexError:
                pass
    average_list = []
    for i in range(max_iter):
        average_list.append(np.average(ith_iter_data[i]))
    return average_list
    

def get_averaged_data(sheet, n_rep, name_data, read_list):
    '''
    Read the desired data from the files under the same theme, and return its averaged form.

    Input:
        sheet: Worksheet that contains the desired data
        n_rep: the number of repetitions(files)
        name_data: List of the names of the data that are included in the worksheet
        read_list: List of Boolean of whether we read the data or not for the data in the worksheet

    Output:
        data_list: List of desired data
        max_iter: Maximum value of the number of iterations among the files
    '''

    averaged_data_list = []
    for i in range(len(read_list)):
        averaged_data_list.append([])

    max_iter, min_iter = 0, 1000000    # They are actually used when the number of iteration of the files is different each other.
    for i in range(len(read_list)):
        if read_list[i]:
            print(f'data of {name_data[i]} is started to be collected')
            data_list = []
            
            row = 2
            for j in range(n_rep):
                # Call the number of iterations at some repetition
                n_iter = sheet.cell(row, column=1).value

                # Update 'min_iter' if it is needed
                if n_iter < min_iter:
                    min_iter = n_iter
                if n_iter > max_iter:
                    max_iter = n_iter
                    
                data_list.append(
                    [sheet.cell(row=index, column=i+1).value for index in range(row+1, row+1+n_iter)]
                )
                row += (n_iter + 1)

            # Obtain the averaged data
            if min_iter != n_iter:
                averaged_data_list[i] = data_average(data_list, max_iter)
            else:
                averaged_data_list[i] = [np.average(np.array(data_list)[:, j]) for j in range(n_iter)]
            del data_list
            
    return averaged_data_list


def get_error_data(sheet, n_rep):
    '''
    Read the error data from the files, and return its averaged form.
    
    Input:
        sheet: Worksheet that contains the error data
        n_rep: The number of repetitions(files)
        
    Output:
        averaged_error_list: List of the error data
    '''
    
    averaged_error_list = []
        
    row = 1
    column = 1
    while sheet.cell(2, column).value is not None:
        max_iter, min_iter = 0, 1000000    # They are actually used when the number of iteration of the files is different each other.
        error_list = []
        
        for _ in range(n_rep):
            n_iter = sheet.cell(row, 1).value
            if n_iter < min_iter:
                min_iter = n_iter
            if n_iter > max_iter:
                max_iter = n_iter
            error_list.append([sheet.cell(index, column).value for index in range(row+1, row+1 + n_iter)])
            row += n_iter+1

        # Obtain the averaged data
        if min_iter != n_iter:
            averaged_error_list.append(data_average(data_list, max_iter))
        else:
            averaged_error_list.append([np.average(np.array(error_list)[:, i]) for i in range(n_iter)])
        row = 1
        column += 1

    del error_list
    return averaged_error_list


def get_gamma_data(result_sheet, state_sheet, real_hamiltonian, n_rep, kappa_index, n_meas_index):
    '''
    Calculate 'gamma' in professor's note to see whether the algorithm is really converging or not.

    Input:
        result_sheet: Worksheet that contains several results
        state_sheet: Worksheet that contains the mean vectors
        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian
        n_rep: The number of repetitions(files)
        kappa_index: Index that corresponds to the concentration parameter
        n_meas_index: Index that corresponds to the number of measurements

    Output:
        avg_gamma_list: List of the averaged value of gamma
        optimal_gamma_list: List of the optimal value of gamma
    '''

    # Initial setting
    dim = len(real_hamiltonian)
    c0 = max(eigvals(real_hamiltonian).real)
    gamma_list = []
    optimal_gamma_list = []
    max_iter, min_iter = 0, 1000000    # They are actually used when the number of iteration of the files is different each other.

    real_hamiltonian_square = np.dot(real_hamiltonian, real_hamiltonian)

    row = 1
    for i in range(n_rep):
        gammas = []
        optimal_gammas = []
        # Call the number of iterations at some repetition
        n_iter = state_sheet.cell(row, column=1).value

        if n_iter < min_iter:
            min_iter = n_iter
        if n_iter > max_iter:
            max_iter = n_iter

        for j in range(row+1, row+1+n_iter):
            state = np.array([state_sheet.cell(row=j, column=k).value for k in range(1, dim+1)])
            expectation_w = np.dot(state, np.dot(real_hamiltonian, state))
            expectation_w_square = np.dot(state, np.dot(real_hamiltonian_square, state))
            prob = 0.5 * (1 + expectation_w)

            kappa = result_sheet.cell(row=j+1, column=1).value
            n_meas = result_sheet.cell(row=j+1, column=2).value
        
            a = (c0 - expectation_w) / (prob * kappa)
            b = np.sqrt(expectation_w_square - expectation_w**2) / (prob * kappa)

            gammas.append(np.sqrt((1 + a * n_meas)**2 / (1 + b**2 * n_meas**2)))
            optimal_gammas.append(np.sqrt(1 + a**2 / b**2))
            
        gamma_list.append(gammas)
        optimal_gamma_list.append(optimal_gammas)
        row += (n_iter + 1)

    # Calculate the averaged value
    if min_iter != n_iter:
        avg_gamma_list = data_average(gamma_list, max_iter)
        avg_optimal_gamma_list = data_average(optimal_gamma_list, max_iter)
    else:
        avg_gamma_list = [np.average(np.array(gamma_list)[:, k]) for k in range(n_iter)]
        avg_optimal_gamma_list = [np.average(np.array(optimal_gamma_list)[:, k]) for k in range(n_iter)]

    del gamma_list, optimal_gamma_list
    return avg_gamma_list, avg_optimal_gamma_list


def get_std_data(sheet, n_rep, n_gen_index, prob_accept_est_index, data_type):
    '''
    Read the datum of 'n_gen' and 'prob_accept_est', and return averaged standard deviation.

    Input:
        sheet: Worksheet that contains several data
        n_rep: The number of repetitions(files)
        n_gen_index: Index that corresponds to the number of generated states.
                     1 should be added when it is actually used.
        prob_accept_est_index: Index that corresponds to the estimated value of the probability of accept.
                               1 should be added when it is actually used.
        data_type: Type of the data, which is 'prob_accept' or 'n_accept'

    Output:
        averaged_std_list: List of the standard deviation
    '''

    max_iter, min_iter = 0, 1000000    # They are actually used when the number of iteration of the files is different each other.

    data_list = [[], []]    # ['n_gen' list, 'prob_accept_est' list]

    std_list = []
    row = 2
    for i in range(n_rep):
        n_iter = sheet.cell(row, 1).value
        if n_iter < min_iter:
            min_iter = n_iter
        if n_iter > max_iter:
            max_iter = n_iter

        n_gen_list = [sheet.cell(index, n_gen_index+1).value for index in range(row+1, row+1 + n_iter)]
        prob_accept_est_list = [sheet.cell(index, prob_accept_est_index+1).value for index in range(row+1, row+1 + n_iter)]

        std = [np.sqrt(n_gen_list[j] * prob_accept_est_list[j] * (1 - prob_accept_est_list[j])) for j in range(n_iter)]
        if data_type == 'prob_accept':
            std = [std[j] / n_gen_list[j] for j in range(n_iter)]
        std_list.append(std)
        row += (n_iter + 1)

    if min_iter != n_iter:
        averaged_std_list = data_average(std_list, max_iter)
    else:
        averaged_std_list = [np.average(np.array(std_list)[:, i]) for i in range(n_iter)]

    del std_list
    return averaged_std_list
        

def save_datas(wb, data_list, error_list, std_prob_list, std_n_list, gamma_list, optimal_gamma_list, name_data):
    '''
    Store the collected data to the workbook.

    Input:
        wb: Workbook that the data will be stored
        data_list: List of desired data
        error_list: List of indidelity
        std_prob_list: List of standard deviation of the probability of accept
        std_n_list: List of standard deviation of the number of accepted states
        gamma_list: List of 'gamma'
        optimal_gamma_list: List of the optimal value of 'gamma'
        name_data: List of the names of the data

    Output:
        No output. Data are just saved here.
    '''

    n_file = len(data_list[0])
    # Several data
    # First data. The code for it is generated to activate the given workbook.
    ws = wb.active
    ws.title = name_data[0]
    for i in range(n_file):
        ws.append(data_list[0][i])
    # Other data
    for i in range(1, len(name_data)):
        ws = wb.create_sheet(name_data[i])
        for j in range(n_file):
            ws.append(data_list[i][j])

    ws_error, ws_std_prob, ws_std_n, ws_gamma = \
              wb.create_sheet('error'), wb.create_sheet('std_prob'), wb.create_sheet('std_n'), wb.create_sheet('gamma')
    # Error
    for i in range(len(error_list)):
        ws_error.append([len(error_list[i])])
        for j in range(len(error_list[i])):
            ws_error.append(error_list[i][j])

    # Standard deviation / gamma
    for i in range(len(std_prob_list)):
        ws_std_prob.append(std_prob_list[i])
        ws_std_n.append(std_n_list[i])
        ws_gamma.append(gamma_list[i])
        ws_gamma.append(optimal_gamma_list[i])
    
