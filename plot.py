import mesa_reader as mr
import matplotlib.pyplot as plt

logs = mr.MesaLogDir("LOGS")

history = logs.history
profile = logs.profile_data(model_number=-1)  # -1 for the last model

plt.figure()
plt.plot(history.log_Teff, history.log_L)
plt.xlabel(r"$\log_{10}(T_{\mathrm{eff}})\ \mathrm{[K]}$")
plt.ylabel(r"$\log_{10}(L)\ [L_\odot]$")
plt.gca().invert_xaxis()

plt.figure()
plt.plot(profile.mass, profile.Rho)
plt.xlabel(r"$M(r)\ [M_\odot]$")
plt.ylabel(r"$\rho\ [\mathrm{g/cm}^3]$")
plt.yscale("log")

plt.show()
