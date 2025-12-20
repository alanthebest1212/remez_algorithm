# Minimax polynomial

Generates Minimax polynomial approximation of function in certain interval.

## How to use

for example:
inside the approximating function we want exponential function

def approximated_function(x):
return math.exp(x)

then we want a quartic polynomial that is the minimax approximation inside the interval [-1, 1]
print(remez_algorithm(4, -1, 1))

> > > [1.000044579997097, 0.9977557342165522, 0.4991983481300676, 0.17655713879338455, 0.043792329836903336]
> > > each index of this array indicates the coefficient for x^n, so out minimax polynomial for e^x inside [-1,1] is:
> > > 1.000044579997097 + 0.9977557342165522x + 0.4991983481300676x^2 + 0.17655713879338455x^3 + 0.043792329836903336x^4

## Theory

To build such polynomial, it is based on the Chebyshev alternation theorem.
For n degree approximation polynomial, we want to have n + 2 oscillation points, i.e. 1 intersection between 2 extremas.
As all oscillation points are equal, the max error is minimized across.
