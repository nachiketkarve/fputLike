import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


isSingleCol = 1
colFrac = 0.8
htFrac = 0.8

doubleColpt = 246
singleColpt = 510

fig_width_pt = (isSingleCol*singleColpt + (1-isSingleCol)*doubleColpt)
inches_per_pt = 1.0/72.27
golden_mean = (np.sqrt(5)-1.0)/2.0
fig_width = fig_width_pt*inches_per_pt
fig_height = fig_width*golden_mean
fig_size = [fig_width*colFrac,fig_width*colFrac*htFrac]
fig_font = 7
params = {'backend' : 'ps',
          'axes.labelsize': fig_font,
          'font.size': fig_font,
          'legend.fontsize': fig_font,
          'xtick.labelsize': fig_font,
          'ytick.labelsize': fig_font,
          'text.usetex': True,
          'figure.figsize': fig_size,
          'font.family': 'serif',
          'font.serif': 'STIX',
          'mathtext.fontset': 'stix'}

plt.rcParams.update(params)




N = 64
E0 = 1.0
k0 = 1


fig1 = plt.figure()

model = "alpha"
nonLins = np.arange(0.1,0.6,0.01)
nonLinsTime = np.array([])
times = np.array([])
threshold = 10000.0

for i in range(len(nonLins)):
    try:
        nonLin = nonLins[i]
        FileName = "./../data/" + model + "Init-N" + str(int(N)) + "-K" + str(int(k0)) + "-E" + "{:.6f}".format(E0) + "-A" + "{:.6f}".format(nonLin) + ".csv"
        df = pd.read_csv(FileName)
        AGPnorm = np.array(df["AGPnorm"].values.tolist())
        En = np.array(df["Energy"].values.tolist())
        t = np.array(df["Time"].values.tolist())

        for j in range(len(t)):
            if AGPnorm[j] > threshold:
                times = np.append(times,t[j])
                nonLinsTime = np.append(nonLinsTime,nonLin)
                break 
        
    except FileNotFoundError:
        continue

p = np.polyfit(np.log(nonLinsTime),np.log(times),1)

plt.plot(nonLinsTime,times,'-o',color='b')
plt.plot(nonLinsTime,np.exp(p[0]*np.log(nonLinsTime)+p[1]),'--',color='b',label=r"$\alpha$-FPUT (PBC), $T\sim\alpha^{%.3f}$"%p[0])



model = "WIB2"
nonLins = np.arange(0.1,0.99,0.01)
nonLinsTime = np.array([])
times = np.array([])
threshold = 10000.0

for i in range(len(nonLins)):
    try:
        nonLin = nonLins[i]
        FileName = "./../data/" + model + "Init-N" + str(int(N)) + "-K" + str(int(k0)) + "-E" + "{:.6f}".format(E0) + "-L" + "{:.6f}".format(nonLin) + ".csv"
        df = pd.read_csv(FileName)
        AGPnorm = np.array(df["AGPnorm"].values.tolist())
        En = np.array(df["Energy"].values.tolist())
        t = np.array(df["Time"].values.tolist())

        for j in range(len(t)):
            if AGPnorm[j] > threshold:
                times = np.append(times,t[j])
                nonLinsTime = np.append(nonLinsTime,nonLin)
                break 
        
    except FileNotFoundError:
        continue

p = np.polyfit(np.log(nonLinsTime),np.log(times),1)

plt.plot(nonLinsTime,times,'-o',color='g')
plt.plot(nonLinsTime,np.exp(p[0]*np.log(nonLinsTime)+p[1]),'--',color='g',label=r"$V = \sum_{i} \frac{1}{3}(q_{i+1}-q_{i})^3 - \frac{1}{24}(q_{i+2}-q_i)^3$ (PBC), $T\sim\alpha^{%.3f}$"%p[0])





plt.legend()
plt.yscale("log")
plt.xlabel("Nonlinearity")
plt.ylabel("Time")

plt.savefig("./../plot/chaosOnset.pdf",dpi=300)
