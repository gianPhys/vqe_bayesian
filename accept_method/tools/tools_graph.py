import numpy as np
from openpyxl import load_workbook


def calculate_avg(lists, n_iter):
    '''
    This function is for the file 'draw_graph_of_estimate'.
    Calculate the average of data from several repetitions, for each iteration.

    Input:
        lists: List of several lists.
               Each list in 'lists' contains 'n_rep' lists (I will call these lists as 'sub-lists'),
               where the length of each sub-list is 'n_iter'.
        n_iter: The number of iterations

    Output:
        avg_lists: List of several lists that the averaging process is done.
                   Each component in 'avg_lists' is thus just a list, which has a length 'n_iter'.    
    '''

    avg_lists = []
    for i in range(len(lists)):
        ith_list = np.array(lists[i])
        avg_lists.append([np.average(ith_list[:, j]) for j in range(n_iter)])

    return avg_lists


def collect_data_for_one_rep(ws_data, lists, n_iter):
    '''
    This function is for the file 'draw_graph_of_estimate'.
    Collect all the data in one repetition given theme.

    Input:
        ws_data: Worksheet that contains data we want to collect
        lists: List of several lists
        n_iter: The number of iteration related to the data

    Output:
        No output. It just saves the data to the lists.
    '''

    # For the convenience, positions of the columns that contain the meaningful data are set in advance.
    columns = [
               2,  # The number of accepted vectors of the data
               4,  # Probability of the data
               5,  # Probability from my estimation
               6,  # Probability from Trung's estimation
               8,  # The number of generated vectors of the data
               9,  # The number of generated vectors from my estimation
               10,  # The number of generated vectors from Trung's estimation
               12,  # Probability w.r.t. the ground vector
               13  # The number of generated vectors w.r.t. the ground vector
               ]

    # Check the error
    if len(lists) != len(columns):
        print('Maybe you should check whether the data you want to collect has been changed.')
        raise InterruptedError

    # Collect the data
    for i in range(len(lists)):
        lists[i].append([ws_data.cell(row=row, column=columns[i]).value for row in range(2, n_iter+2)])
