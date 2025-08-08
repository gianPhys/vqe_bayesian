import tools
import numpy as np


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


def error_info(sheet, n_rep, n_delta=3):
    '''
    Read the error data from the files and return it.
    
    Input:
        sheet: Worksheet that contains the error data
        n_rep: the number of repetitions(files)
        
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
            
