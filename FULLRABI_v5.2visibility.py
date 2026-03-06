# import matplotlib.pyplot as plt
# import numpy as np
# from scipy.optimize import curve_fit


# for d in [2, 3]:
#     # distance 2:
#     if d == 2:


#         p = [0.001, 0.0, 0.005, 0.006, 0.002, 0.003, 0.004]
#         vis = [0.9776467933804239, 1.0000000000000335, 0.8798036134589242, 0.8505207372473673, 0.9553063960240585, 0.9315643954364594, 0.9069585730466206]
#         sig = [0.007583146092997829, 1.5624779433114682e-08, 0.033991758607630415, 0.03976665635731648, 0.014712060237298492, 0.021030816140670386, 0.028074147580095164]

#     if d == 3:

#         p = [0.003, 0.004, 0.001, 0.0005, 0.002, 0.0, 0.005, 0.006]
#         vis = [0.8833395749851645, 0.8156555625556154, 0.9745857365518645, 0.9891248396444426, 0.9330230085035907, 1.000109370646272, 0.7486384187107911, 0.6331140810713398]
#         sig = [0.019159584395283626, 0.024384556163582163, 0.006173147534013681, 0.002955002811085548, 0.012966393026543798, 0.0002265900857889764, 0.029688828732386745, 0.03471548370078974]


#     # Equation to fit to:
#     def neg_exp(p, k):
#         return 2 - np.exp(k * p)

#     params, _ = curve_fit(neg_exp, p, vis, p0 = 1)
#     k = params[0]
#     print(f"V(p) = 2 - exp({k:.3g} * p)\n")


#     plt.errorbar(p, vis, yerr=sig, fmt='o', capsize=5, ecolor='orange', markerfacecolor='blue')
#     plt.xlabel('p')
#     plt.ylabel('Visibility')
#     plt.title(f'd = {d} Rabi curve visibility versus error rate $p$')
#     # plt.xlim(-0.002, 0.022)
#     plt.ylim(0.4, 1.1)
#     plt.grid(True)
#     plt.savefig(f"Results/visibilities/d{d}plot.pdf")
#     plt.clf()


import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

data = {
    2: {
        'p': [0.001, 0.0, 0.005, 0.006, 0.002, 0.003, 0.004],
        'vis': [0.9776467933804239, 1.0000000000000335, 0.8798036134589242,
                0.8505207372473673, 0.9553063960240585, 0.9315643954364594, 0.9069585730466206],
        'sig': [0.007583146092997829, 1.5624779433114682e-08, 0.033991758607630415,
                0.03976665635731648, 0.014712060237298492, 0.021030816140670386, 0.028074147580095164],
        'color': 'blue',
        'fit_color': 'grey'
    },
    3: {
        'p': [0.003, 0.004, 0.001, 0.0005, 0.002, 0.0, 0.005, 0.006],
        'vis': [0.8833395749851645, 0.8156555625556154, 0.9745857365518645,
                0.9891248396444426, 0.9330230085035907, 1.000109370646272,
                0.7486384187107911, 0.6331140810713398],
        'sig': [0.019159584395283626, 0.024384556163582163, 0.006173147534013681,
                0.002955002811085548, 0.012966393026543798, 0.0002265900857889764,
                0.029688828732386745, 0.03471548370078974],
        'color': 'red',
        'fit_color': 'darkgrey'
    }
}

def parabola_fixed_c(p, a, b):
    return a * p**2 + b * p + 1

plt.figure(figsize=(7,5))

for d in [2, 3]:
    p = np.array(data[d]['p'])
    vis = np.array(data[d]['vis'])
    sig = np.array(data[d]['sig'])
    
    # Fit quadratic with c=1
    params, _ = curve_fit(parabola_fixed_c, p, vis)
    a, b = params
    print(f"d={d}: V(p) = {a:.3g} * p² + {b:.3g} * p + 1")
    
    # Plot data with error bars (error bars match dot color)
    alpha_val = 0.6 if d==3 else 1.0  # red dots semi-transparent
    plt.errorbar(p, vis, yerr=sig, fmt='o', capsize=5, 
                 ecolor=data[d]['color'], markerfacecolor=data[d]['color'], 
                 label=f'd={d} data', markersize=6, alpha=alpha_val)
    
    # Plot fit as dashed line (black or grey)
    p_fit = np.linspace(0, 0.007, 200)
    plt.plot(p_fit, parabola_fixed_c(p_fit, a, b), linestyle='--', 
             color=data[d]['fit_color'], label=f'd={d} fit')

plt.xlabel('p')
plt.ylabel('Visibility')
plt.title('Rabi curve visibility versus error rate $p$ for d=2 and d=3')
plt.ylim(0.4, 1.1)
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.savefig("Results/visibilities/d2_d3_visibilities.pdf")
