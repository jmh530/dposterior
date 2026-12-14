# Optional high precision oracle, Python 3.10+ standard library.
# Newton refine the standard library seed using the integral of exp(-t*t/2).
from decimal import Decimal as D, getcontext
from statistics import NormalDist

getcontext().prec = 760  # allow cancellation for p near 2^-1074
a, b, t, power = D(1), 1 / D(2).sqrt(), D(".25"), 1
for _ in range(11):
    mid = (a + b) / 2
    t -= power * (a - mid)**2
    a, b, power = mid, (a*b).sqrt(), 2*power
root = ((a+b)**2 / (2*t)).sqrt()


def inverse(p):
    z = D(NormalDist().inv_cdf(float(p)))
    for _ in range(2):
        term = value = z
        k = 1
        while True:
            term *= -z*z / (2*k)
            updated = value + term / (2*k+1)
            if updated == value:
                break
            value = updated
            k += 1
        z -= (value + (D(".5")-p)*root) * (z*z/2).exp()
    return z


for p in [D(".125"), D("1e-20"), D("1e-300"), D(2)**-1074,
          D(".625")/D("4000.25"), D(".625")/D("1000000000000000000.25")]:
    print(f"{p:.8g} {inverse(p):.24g}")
