import tools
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


def error_info(sheet, n_rep, n_delta=1):
    '''
    Read the error data from the files and return it.
    
    Input:
        sheet: Worksheet that contains the error data
        n_rep: The number of repetitions(files)
        
    Output:
        error_list: List of the error data
    '''
    
    error_list = []
    for i in range(n_delta):
        error_list.append([])
        
    order = 1
    for i in range(n_rep):
        # Call the number of iterations at some repetition
        n_iter = sheet.cell(row=order, column=1).value
        #print(n_iter, order, sheet.cell(row=order, column=2).value, sheet.cell(row=order, column=3).value)

        for j in range(n_delta):
            error_list[j].append(
                [sheet.cell(row=index, column=j+1).value for index in range(order+1, order+1+n_iter)]
                )
        order += (n_iter + 1)
    return error_list


def gamma_info(result_sheet, state_sheet, real_hamiltonian, n_rep, n_iter):
    '''
    Calculate 'gamma' in professor's note to see whether the algorithm is really converging or not.

    Input:
        result_sheet: Worksheet that contains several results
        state_sheet: Worksheet that contains the mean vectors
        real_hamiltonian: Hamiltonian that is transformed from the qubit Hamiltonian
        n_rep: The number of repetitions(files)
        n_iter: The number of iterations

    Output:
    '''

    # Initial setting
    dim = len(real_hamiltonian)
    c0 = max(eigvals(real_hamiltonian).real)
    gamma_list = []
    optimal_gamma_list = []

    real_hamiltonian_square = np.dot(real_hamiltonian, real_hamiltonian)

    order = 1
    for i in range(n_rep):
        gammas = []
        optimal_gammas = []
        # Call the number of iterations at some repetition
        n_iter = state_sheet.cell(row=order, column=1).value

        for j in range(order+1, order+1+n_iter):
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
        order += (n_iter + 1)
        

    # Calculate the averaged value
    avg_gamma_list = [np.average(np.array(gamma_list)[:, k]) for k in range(n_iter)]
    avg_optimal_gamma_list = [np.average(np.array(optimal_gamma_list)[:, k]) for k in range(n_iter)]
    return avg_gamma_list, avg_optimal_gamma_list
    

def various_info(sheet, n_rep, name_data, read_list):
    '''
    Read desired data from the files under the same theme.
    Then, return the data that are read from the files and the maximum number of iterations among the files.

    Input:
        sheet: Worksheet that contains the desired data
        n_rep: the number of repetitions(files)
        name_data: List of the names of the data that are included in the worksheet
        read_list: List of Boolean of whether we read the data or not for the data in the worksheet

    Output:
        data_list: List of desired data
        max_iter: Maximum value of the number of iterations among the files
    '''

    data_list = []
    for i in range(len(read_list)):
        data_list.append([])

    max_iter = 0    # It is actually used when the number of iteration of the files is different each other.
    for i in range(len(read_list)):
        if read_list[i]:
            print(f'data of {name_data[i]} is started to be collected')
            order = 2
            for j in range(n_rep):
                # Call the number of iterations at some repetition
                n_iter = sheet.cell(row=order, column=1).value

                # Update 'max_iter' if it is needed
                if n_iter > max_iter:
                    max_iter = n_iter
                data_list[i].append(
                    [sheet.cell(row=index, column=i+1).value for index in range(order+1, order+1+n_iter)]
                )
                order += (n_iter + 1)
                #print(f'{j+1}th repetition is end')
                
    return data_list, max_iter


def save_datas(wb, data_list, name_data):
    '''
    Store the collected data to the workbook.

    Input:
        wb: Workbook that the data will be stored
        data_list: List of desired data
        name_data: List of the names of the data

    Output:
        No output. Data are just saved here.
    '''

    n_file = len(data_list[0])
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
            
