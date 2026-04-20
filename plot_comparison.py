import numpy as np
import io

import closed_form as CF
import simulation_walks as SW
import limiting_distribution as LD
import parametrization_walks as PW

theta = np.pi/3
phi = np.pi/4
xi = np.pi/2

delta = -0.5

t = 4
t_line = np.linspace(-t,t,t+1)

U = PW.unitary_param(theta,0,0)
Psi = PW.psi_param(phi,xi)

sim_q = SW.simulation_walk(U,Psi,t)["probs"][-1]
sim_c = SW.simulation_classically_correlated_walk(delta,0.5,t)["probs"][-1]
clo_c = CF.closed_form_classical(delta,0.5,t)["probs"]
clo_o = CF.closed_form(U,Psi,t)["probs"]
clo_n = CF.corrected_closed_form(U,Psi,t)["probs"]
t_c,lim_c = LD.limit_distr_classical_x(delta,100,t)
t_q,lim_q = LD.limit_distr_quantum_param_x(theta,phi,xi,100,t)

data_step = [t_line,sim_q,clo_o,clo_n,sim_c,clo_c]
data_q = [t_q,lim_q]
data_c = [t_c,lim_c]

for data_i in data_step:
    print(data_i,type(data_i))

with io.open("Tabs/Comparison.dat","w") as file:
    file.write("\n".join(["\t".join([str(data_ij) for data_ij in data_i]) for data_i in zip(*data_step)]))
with io.open("Tabs/Comparison_Q.dat","w") as file:
    file.write("\n".join(["\t".join([str(data_ij) for data_ij in data_i]) for data_i in zip(*data_q)]))
with io.open("Tabs/Comparison_C.dat","w") as file:
    file.write("\n".join(["\t".join([str(data_ij) for data_ij in data_i]) for data_i in zip(*data_c)]))
