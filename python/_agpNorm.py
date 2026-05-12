import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

N = 8
E0 = 1.0
k0 = 1
model = "WIB2"

nonLins = np.arange(0.2,0.6,0.01)

fig1 = plt.figure()
fig2 = plt.figure()

for i in range(len(nonLins)):
    try:
        nonLin = nonLins[i]
        FileName = "./../data/" + model + "Init-N" + str(int(N)) + "-K" + str(int(k0)) + "-E" + "{:.6f}".format(E0) + "-L" + "{:.6f}".format(nonLin) + ".csv"
        df = pd.read_csv(FileName)
        AGPnorm = np.array(df["AGPnorm"].values.tolist())
        En = np.array(df["Energy"].values.tolist())
        t = np.array(df["Time"].values.tolist())
    except FileNotFoundError:
        continue

    plt.figure(fig1.number)
    plt.plot(t,AGPnorm,label=r"$\lambda$ = %.3f"%nonLin)

    plt.figure(fig2.number)
    plt.plot(t,En,label=r"$\lambda$ = %.3f"%nonLin)

plt.figure(fig1.number)
plt.legend()

plt.figure(fig2.number)
plt.legend()

plt.show()