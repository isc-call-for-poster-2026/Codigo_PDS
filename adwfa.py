import numpy as np

x = np.array([0, 1, 2, 3])
y = np.array([0, 1, 4, 9])

area = np.trapezoid(y, x)
print(area)

