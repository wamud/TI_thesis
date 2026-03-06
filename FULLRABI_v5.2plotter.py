# import numpy as np
# import qutip
# import matplotlib.pyplot as plt
# from scipy import optimize


# cutoffcount = 1000

# # Charger le fichier

# filename = "Results/processed data/d3rotated_17q_p0.0010_theta0.250π_phi0.000π_sweeps3, post-selected 7301989 of 22400000.npz"

# data = np.load(filename)

# # File contains: 
# # d, phicoef, thetacoef, p, samples, n_selected, xLp, yLp, zLp, identifier, trajcounts, trajprobs, problogical0, thetaLarray, groupedthetas, groupedcounts, groupedprobs, numsweeps.
# for key in data.files:  # save all the variables with their own name:
#     globals()[key] = data[key]



# ### Plotter code

# dotsize_analytical = 5  # (for scatter plot)
# dotsize_simulation = 15  #(for scatter plot)



# # # Plot analytical values of trajectories that appeared in the simulation
# # x = np.arange(0,2*np.pi,0.01*np.pi)   # start,stop,step
# # y = (np.cos(x/2))**2 
# # plt.plot(x/np.pi,y, c = 'C0',linewidth = 0.5)    #the cos^2 curve
# # plt.xlabel('logical θ (π)')
# # plt.ylabel('P(0 logical)')
# # plt.title('φ = {}π, θ = {}π, p = {}, (samples = {}, post-select = {}) analytical'.format(format(phicoef, '.3f'),format(thetacoef, '.3f'),p,samples,n_selected))

# # # add analytical values of trajectories which appeared in simulated experiment:
# # xscat = thetaLarray
# # yscat = analyticalprobarray
# # plt.scatter(xscat,yscat, s = dotsize_analytical)

# # plt.savefig("Results/rabi curves/analytical φ={}π, θ={}π, p={} ({} samples, {} post-selected) id {}.png".format(format(phicoef, '.4f'),format(thetacoef, '.4f'), p, samples,n_selected,identifier))
# # plt.clf()



# # Bloch sphere analytical graph (visualising the analtical values on bloch sphere)
# B = qutip.Bloch()
# B.figsize = [5,6.2]
# B.make_sphere()
# B.zlabel = ["φ = {}π  , θ = {}π \n ∣0⟩ᴸ".format(format(phicoef, '.2f'),format(thetacoef, '.2f')),'  ∣1⟩ᴸ'] 
# B.zlpos = [1.3,-1.25]
# pnts = [xLp, yLp, zLp]
# B.point_size = [15]
# B.point_marker = ["o"]
# # B.point_color = ['#%02x%02x%02x' % (int(r*255), int(g*255), int(b*255)) for r,g,b in colours]
# B.add_points(pnts,'m')
# B.render()
# B.fig.savefig("Results/bloch spheres/d{}, φ = {}π, θ = {}π, p = {}, r = {}, post-select {} of {}.png".format(d,format(phicoef, '.3f'),format(thetacoef, '.3f'),p, numsweeps, n_selected, samples))


# # Plot Rabi curve with results from simulation


# plt.clf()    #get rid of the analytical points (saved under curve - analytical)
# plt.close()

# # First delete any entries that were arrived at less times than 'cutoff':
# mask = groupedcounts >= cutoffcount
# groupedthetas = groupedthetas[mask]
# groupedcounts = groupedcounts[mask]
# groupedprobs = groupedprobs[mask]



# x = groupedthetas
# y = groupedprobs


# def form(theta, V):
#     return 0.5 + (V / 2) * np.cos(np.pi * theta) # 0.5 + 0.5cosθ is usual Rabi curve. 

# param, covariance = optimize.curve_fit(form, x, y, [1])

# V = param[0]
# sigma = np.sqrt(covariance[0, 0])
# print(f"V = {V}")
# print(f"σ = {sigma}")


# # Plot the data points:
# plt.scatter(x, y, label='data', s = dotsize_simulation, zorder = 2)


# # Plot the fit:
# x_sort = np.linspace(0, 2, 500)
# y_fit = 0.5 + (V / 2) * np.cos(np.pi * x_sort)
# plt.plot(x_sort, y_fit, label='fit', c = 'magenta', linewidth = 1.5, zorder = 3)

# # # Plot the ideal rabi curve:
# # a = np.arange(0,2*np.pi,0.01*np.pi)   # start,stop,step; setting up a cos^2 curve to plot points over / compare against 
# # b = (np.cos(a/2))**2 
# # plt.plot(a / np.pi, b, c = 'C0', linewidth = 1, linestyle = '--', zorder = 1)   


# # Plot parameters and save fig:
# buf = 0.05
# plt.xlim(-buf, 2 + buf)
# plt.ylim(-buf, 1 + buf)
# plt.grid()

# plt.xlabel('logical θ (π)')
# plt.ylabel('P(0 logical)')
# plt.title(f" p = {p} ,  V = {V:.3f}    (d{d} , φ = {phicoef:.3f}π , θ = {thetacoef:.3f}π , r = {numsweeps})")


# plt.legend(loc = 'best')    #gives a legend to whichever ones you've labelled

# plt.savefig(f"Results/rabi curves/d{d}, φ = {phicoef:.3f}π, θ = {thetacoef:.3f}π, p = {p}, r = {numsweeps}, post-select {n_selected} of {samples}.png")
# plt.savefig("scrap.png")

# plt.clf()
# plt.close()

############################################################################################################################################


import numpy as np
import qutip
import matplotlib.pyplot as plt
from scipy import optimize


from pathlib import Path


# Matplotlib
plt.rcParams.update({
    'font.size': 20,
    'axes.labelsize': 20,
    'axes.titlesize': 24,
    'xtick.labelsize': 20,
    'ytick.labelsize': 20,
    'legend.fontsize': 20
})

# # QuTiP Bloch
# B.label_font_size = 24
# B.tick_font_size = 20
# B.point_label_font_size = 24



cutoffcount = 100
folder = Path("Results/processed data")

ps = []
vis = []
sig = []

d = 3


for filepath in folder.glob(f"*d{d}rotated*sweeps3*.npz"):

    # print(f"Processing {fil`pepath.name}")

    data = np.load(filepath)

    # Unpack variables
    for key in data.files:
        globals()[key] = data[key]


    # -------------------------
    # Bloch sphere plot
    # -------------------------
    B = qutip.Bloch()
    B.figsize = [5, 6.2]
    B.make_sphere()
    B.zlabel = [
        "φ = {}π  , θ = {}π \n ∣0⟩ᴸ".format(format(phicoef, '.2f'), format(thetacoef, '.2f')),
        "  ∣1⟩ᴸ"
    ]
    B.zlpos = [1.3, -1.25]

    pnts = [xLp, yLp, zLp]
    B.point_size = [15]
    B.point_marker = ["o"]
    B.add_points(pnts, 'm')
    B.render()
    B.fig.savefig(
        "Results/bloch spheres/d{}, φ = {}π, θ = {}π, p = {}, r = {}, post-select {} of {}.png"
        .format(d, format(phicoef, '.3f'), format(thetacoef, '.3f'),
                p, numsweeps, n_selected, samples)
    )

    # -------------------------
    # Rabi curve fit with binomial uncertainties
    # -------------------------

    plt.clf()
    plt.close()

    # Apply cutoff
    mask = groupedcounts >= cutoffcount
    groupedthetas = groupedthetas[mask]
    groupedcounts = groupedcounts[mask]
    groupedprobs = groupedprobs[mask]

    x = groupedthetas
    y = groupedprobs
    n = groupedcounts

    # Binomial standard error
    epsilon = 1e-12  # prevents zero variance at p=0 or 1
    sigma_y = np.sqrt((y * (1 - y) + epsilon) / n)

    def form(theta, V):
        return 0.5 + (V / 2) * np.cos(np.pi * theta)

    if len(y) == 0: 
        continue 
    
    # Weighted fit
    param, covariance = optimize.curve_fit(
        form,
        x,
        y,
        p0=[1],
        sigma=sigma_y,
        absolute_sigma=True
    )

    V = param[0]
    sigma_V = np.sqrt(covariance[0, 0])

    # Compute residuals
    residuals = y - form(x, V)

    # Chi-squared
    chi2 = np.sum((residuals / sigma_y) ** 2)

    # Degrees of freedom (1 fitted parameter: V)
    dof = len(y) - 1

    if dof > 0:
        reduced_chi2 = chi2 / dof
    else:
        reduced_chi2 = np.nan

    # print(f"Reduced chi^2 = {reduced_chi2}")

    # If noise model underestimates variance, inflate covariance
    if reduced_chi2 > 1:
        covariance_rescaled = covariance * reduced_chi2
        sigma_V_rescaled = np.sqrt(covariance_rescaled[0, 0])
    else:
        sigma_V_rescaled = sigma_V

    # print(f"Original σ_V = {sigma_V}")
    # print(f"Rescaled σ_V = {sigma_V_rescaled}")

    ps.append(float(p))
    vis.append(float(V))
    sig.append(float(sigma_V_rescaled))

    # print(f"d = {d}")
    # print(f"p = {p}")
    # print(f"V = {V}")
    # print(f"σ = {sigma_V_rescaled}")

    # -------------------------
    # Plot
    # -------------------------

    plt.scatter(x, y, s=15, zorder=2, label='data')

    x_sort = np.linspace(0, 2, 500)
    y_fit = form(x_sort, V)
    plt.plot(x_sort, y_fit, c='magenta', linewidth=1.5, zorder=3, label='fit')

    buf = 0.05
    plt.xlim(-buf, 2 + buf)
    plt.ylim(-buf, 1 + buf)
    plt.grid()

    plt.xlabel('logical θ (π)')
    plt.ylabel('P(0 logical)')
    plt.title(
        f"p = {p}")
        #, V = {V:.3f} "f"(d{d}, φ = {phicoef:.3f}π, θ = {thetacoef:.3f}π, r = {numsweeps})")

    # plt.legend(loc='best')

    ax = plt.gca()                  # Get current axes
    ax.set_yticklabels([])           # Hide tick labels
    ax.tick_params(axis='y', length=0)  # Remove tick markers (lines)
    plt.ylabel('')                   # Remove y-axis label
    ax.yaxis.grid(True)              # Keep grid lines



    xtick_positions = [0, 0.5, 1, 1.5, 2]
    xtick_labels = [r"$0$", r"$\frac{1}{2}$", r"$1$", r"$\frac{3}{2}$", r"$2$"]

    plt.xticks(xtick_positions, xtick_labels)

    plt.xlabel('logical θ (π)')


    plt.savefig(
        f"Results/rabi curves/d{d}, φ = {phicoef:.3f}π, θ = {thetacoef:.3f}π, "
        f"p = {p}, r = {numsweeps}, post-select {n_selected} of {samples}.svg"
    )
    plt.savefig("scrap.png")

    plt.clf()
    plt.close()

print(f"d = {d}")
print(f"p = {ps}")
print(f"vis = {vis}")
print(f"sig = {sig}")
