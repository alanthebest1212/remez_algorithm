import math


def approximated_function(x):
    return math.exp(x)
    
def initial_point(n ,a ,b):
    # start with chebyshev node for stability in high n
    # in side the interval [-1, 1]
    
    cheby_node = []
    for i in range(n):
        cheby = math.cos(math.pi * (2*(i + 1) - 1)/(2 * n))
        # fit it to arbitrary interval [a, b]
        x_node = interval_mapping(cheby,a,b)
        y_value = approximated_function(x_node)
        cheby_node.append([x_node, y_value])
    return cheby_node

def interval_mapping(x,a,b):
    # mapping from default interval [-1, 1] in chebysehv
    # to arbitrary interval [a, b]
    x = (x*(b-a) + (a + b)) / 2
    return x
def pivot_entry(a):
    entry = []
    for i in range(len(a)):
        column  = -1
        for j in range(len(a[0])):
            if a[i][j] != 0:
                column = j
                break
        entry.append(column)
    return entry

def gaussian_eliminimation(a):
    b = [[0]*len(a[0])]*len(a)
    a_row = []
    pivot = None
    # REF form
    for i in range(len(a) - 1):
        if (a[i][i] != 0):
            row = i
            pivot = a[i][i]
        if (pivot == None):
            continue
        row_red = a[i + 1][row] / pivot
        print(row_red)
        for j in range(0, len(a[0])):
            a[i + 1][j] = a[i + 1][j] - a[row][j] * row_red
    print(a)
    # sort matrix to triangle form for edge cases
    entry = pivot_entry(a)
    # now put row a in matrix b one by one sorted
    b_row = 0
    true_row = 0
    while(true_row < len(a[0])):
        for i in range(len(entry)):
            if true_row == entry[i]:
                b[b_row] = a[i]
                b_row += 1
                break
        true_row += 1
    # backward substution
    # start by getting pivot position
    b_pivot = []
    for row in b:
        empty_row = True
        for i in range(len(row)):
            if row[i] != 0:
                empty_row = False
                b_pivot.append(i)
                break
        if (empty_row):
            b_pivot.append(-1)
    #print(b)
    # now back sub
    row = len(b)
    col = len(b[0])
    entry = pivot_entry(b)
    print(b)
    return 0
    for i in range(row - 1):
        pivot_position = entry[(row - 1) - i]
        if (pivot_position == -1):
            continue
        pivot = b[(row - 1) - i][pivot_position]
        
        for j in range(1, row - i):
            back_sub = b[(row - 1) - i - j][pivot_position] / pivot
            for k in range(pivot_position, row + 1):
                b[(row - 1) - i - j][k] = b[(row - 1) - i - j][k] - b[(row - 1) - i][k] * back_sub
    return b
a = [[1,2,3,4],[4,3,2,1],[2,2,2,2],[4,3,5,6]]
print(a)
print(gaussian_eliminimation(a))


def remez_algorithm(n, a, b):
    data_point = initial_point(n + 2, a, b)
    vand_matrix = []
    # build the vandermonde matrix from the node to have a linear system
    for row in range(0, n + 2):
        vand_row  = []
        for exp in range(0, n + 2):
            pol_value = data_point[row][0] ** exp
            vand_row.append(pol_value)
        vand_row.append((-1)**row)
        vand_matrix.append(vand_row)
    a = gaussian_eliminimation(vand_matrix)
    return a

#remez_algorithm(2, -1, 1)