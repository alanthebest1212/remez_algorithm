import math
import json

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

def build_matrix(data_point, n):
    vand_matrix = []
    for row in range(0, n + 2):
        vand_row  = []
        for exp in range(0, n + 1):
            pol_value = data_point[row][0] ** exp
            vand_row.append(pol_value)
        vand_row.append((-1)**row)
        vand_row.append(data_point[row][1])
        vand_matrix.append(vand_row)
    return vand_matrix

def calculate_polynomial(p,x):
    y = 0
    for i in range(len(p)):
        y += p[i] * (x**i)
    return y

def pivot_entry(a):
    entry = []
    for i in range(len(a)):
        column  = -1
        for j in range(len(a[0])):
            if abs(a[i][j]) > 5*(10**-13):
                column = j
                break
        entry.append(column)
    return entry

def gaussian_eliminimation(a):
    b = [[0]*len(a[0])]*len(a)
    a_row = []
    # REF form
    for i in range(len(a) - 1):
        pivot = None
        if (a[i][i] != 0):
            row = i
            pivot = a[i][i]
        if (pivot == None):
            continue
        for k in range(i, len(a) - 1):
            row_red = a[k + 1][i] / pivot
            for j in range(0, len(a[0])):
                a[k + 1][j] = a[k + 1][j] - a[row][j] * row_red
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
            if abs(row[i]) > 5*(10**-13):
                empty_row = False
                b_pivot.append(i)
                break
        if (empty_row):
            b_pivot.append(-1)
    # now back sub
    row = len(b)
    col = len(b[0])
    for i in range(row - 1, -1, -1):
        if (b_pivot[i] == -1):
            continue
        pivot_col = b_pivot[i]
        
        for j in range(pivot_col, col):
            pivot_value = b[i][pivot_col]
            for k in range(i):
                factor = b[k][pivot_col] / pivot_value
                for c in range(pivot_col, col):
                    b[k][c] = b[k][c] - factor * b[i][c]
    # scale all pivot coefficient to 1
    for i in range(len(b)):
        factor = 0
        if b_pivot[i] == -1:
            continue
        factor = 1/b[i][b_pivot[i]]
        b[i][b_pivot[i]] = 1
        b[i][-1] *= factor
    return b

def max_error(f, p, a, b):
    step = (b - a)/ 1000
    x = a
    max_err = 0
    while (x < b):
        pol_value = calculate_polynomial(p, x)
        fct_value = f(x)
        err = abs(pol_value - fct_value)
        if err > max_err:
            max_err = err
        x += step
    return max_err


def find_nodes(f, p, a, b):
    node = []
    step = (b-a)/1000
    x = a + step
    zero = []
    # first find all 0 in f - p 
    while (x < b):
        err = abs(f(x) - calculate_polynomial(p, x))
        prev_err = abs(f(x - step) - calculate_polynomial(p, x - step))
        next_err = abs(f(x + step) - calculate_polynomial(p, x + step))
        if ((err <  prev_err) and (err < next_err)):
            zero += [x]
        x += step
    max_err = 0
    x_node = zero[0]
    counter = 0
    x = zero[0]
    node += [a]
    while x < zero[-1]:
        err = abs(f(x) - calculate_polynomial(p, x))
        if err > max_err:
            max_err = err
            x_node = x
        
        if x > zero[counter + 1]:
            counter += 1
            node += [x_node]
            max_err = 0
            x_node = zero[counter]
        x += step
    node += [x_node]
    node += [b]
    return node


def remez_algorithm(n, a, b):
    data_point = initial_point(n + 2, a, b)
    vand_matrix = []
    # build the vandermonde matrix from the node to have a linear system
    vand_matrix = build_matrix(data_point, n)
    linear_system = gaussian_eliminimation(vand_matrix)
    error_limit = linear_system[-1][-1]
    p = [linear_system[k][-1] for k in range(len(linear_system)-1)]
    error = max_error(approximated_function, p, a, b)
    while (abs(error - error_limit) > 0.001):
        data_point = []
        node = find_nodes(approximated_function, p, a, b)
        for x in node:
            y = approximated_function(x)
            data_point.append([x,y])
        vand_matrix = build_matrix(data_point, n)
        linear_system = gaussian_eliminimation(vand_matrix)
        error_limit = linear_system[-1][-1]
        p = [linear_system[k][-1] for k in range(len(linear_system)-1)]
        print(error - error_limit)
        error = max_error(approximated_function, p, a, b)
    return p


def main():
    p = remez_algorithm(6, -5, 2)
    print(p)
    with open("coeffs.json", "w") as f:
        json.dump(p, f)

main()