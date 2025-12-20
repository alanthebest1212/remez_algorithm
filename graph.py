import json
import math
import matplotlib.pyplot as plt

with open("coeffs.json") as f:
    coeffs = json.load(f)

def f(x):
    return math.exp(x)

def p(x):
    return sum(coeffs[i] * x**i for i in range(len(coeffs)))

# sample points
N = 2000
xs = [ -1 + 2*i/N for i in range(N+1) ]

fx = [ f(x) for x in xs ]
px = [ p(x) for x in xs ]
err = [ fx[i] - px[i] for i in range(len(xs)) ]

# ---------- Plot f and p ----------
plt.figure()
plt.plot(xs, fx, label="e^x", linewidth=2)
plt.plot(xs, px, label="minimax p(x)", linewidth=2)
plt.legend()
plt.title("e^x vs minimax polynomial")
plt.xlabel("x")
plt.ylabel("y")

# ---------- Plot error ----------
E = max(abs(e) for e in err)

plt.figure()
plt.plot(xs, err, label="error", linewidth=2)
plt.axhline(E, linestyle="--", label="+E")
plt.axhline(-E, linestyle="--", label="-E")
plt.legend()
plt.title("Error function (equioscillation)")
plt.xlabel("x")
plt.ylabel("error")

plt.show()
