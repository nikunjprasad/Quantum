import cirq
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize
import sympy

n_qubits=int(input("Enter number of qubits:- "))
rng=np.random.default_rng(42)

qubits=cirq.LineQubit.range(n_qubits)
hamiltonian=cirq.PauliSum()

for idx in range(n_qubits-1):
    bond_strength=rng.uniform(-1.5,0.5)
    hamiltonian+=bond_strength*cirq.Z(qubits[idx])*cirq.Z(qubits[idx+1])
for idx in range(n_qubits):
    hamiltonian+=-0.8*cirq.X(qubits[idx])

exact_energy=np.min(np.linalg.eigvalsh(hamiltonian.matrix()))

def build_vqe_ansatz(qubit_list,layers):
    circuit=cirq.Circuit()
    num_params=len(qubit_list)*layers*2
    params=sympy.symbols(f"theta_0:{num_params}")
    idx=0
    for _ in range(layers):
        for q in qubit_list:
            circuit.append(cirq.ry(params[idx]).on(q))
            idx+=1
        for i in range(len(qubit_list)-1):
            circuit.append(cirq.CNOT(qubit_list[i],qubit_list[i+1]))
        for q in qubit_list:
            circuit.append(cirq.ry(params[idx]).on(q))
            idx+=1
    return circuit,params

layers=2
qc_template,params=build_vqe_ansatz(qubits,layers)
simulator=cirq.Simulator()

energy_history=[]
param_history=[]

def objective(angle_values):
    resolver=cirq.ParamResolver(dict(zip(params,angle_values)))
    result=simulator.simulate_expectation_values(qc_template,observables=[hamiltonian],param_resolver=resolver)
    energy=result[0].real
    energy_history.append(energy)
    param_history.append(angle_values.copy())
    return energy

init_params=rng.uniform(0,2*np.pi,len(params))
res=minimize(objective,init_params,method="COBYLA",options={"maxiter":1000})
final_resolver=cirq.ParamResolver(dict(zip(params,res.x)))
final_result=simulator.simulate(qc_template,param_resolver=final_resolver)
probs_array=np.abs(final_result.final_state_vector)**2
probs={format(i,f"0{n_qubits}b"):float(p) for i,p in enumerate(probs_array)}

fig, axes = plt.subplots(1, 3, figsize=(18, 5))

axes[0].plot(energy_history, color="#1f77b4", linewidth=2, label="VQE Energy")
axes[0].axhline(
    exact_energy,
    color="#2ca02c",
    linestyle="--",
    label=f"Exact Ground ({exact_energy:.4f})",
)
axes[0].set_title("1. Classical Optimizer Progress")
axes[0].set_xlabel("Optimization Step")
axes[0].set_ylabel("Energy")
axes[0].legend()
axes[0].grid(alpha=0.3)

top_items = sorted(probs.items(), key=lambda x: x[1], reverse=True)[:10]
states = [bs for bs, _ in top_items]
values = [p * 100 for _, p in top_items]
bar_colors = ["#2ca02c" if p > 0.05 else "#7f7f7f" for _, p in top_items]

axes[1].bar(states, values, color=bar_colors)
axes[1].set_title("2. Ground State Superposition (Top 10)")
axes[1].set_ylabel("Probability (%)")
axes[1].set_xlabel("Basis State")
axes[1].tick_params(axis="x", rotation=45)
axes[1].grid(axis="y", alpha=0.3)

p0_grid = np.linspace(0, 2 * np.pi, 35)
p1_grid = np.linspace(0, 2 * np.pi, 35)
Z = np.zeros((len(p1_grid), len(p0_grid)))

for i, y_val in enumerate(p1_grid):
    for j, x_val in enumerate(p0_grid):
        test_params = res.x.copy()
        test_params[0] = x_val
        test_params[1] = y_val
        test_res = cirq.ParamResolver(dict(zip(params, test_params)))
        Z[i, j] = simulator.simulate_expectation_values(
            qc_template, observables=[hamiltonian], param_resolver=test_res
        )[0].real

contour = axes[2].contourf(p0_grid, p1_grid, Z, levels=25, cmap="viridis")
plt.colorbar(contour, ax=axes[2], label="Energy")

path = np.array(param_history)
axes[2].plot(
    path[:, 0] % (2 * np.pi),
    path[:, 1] % (2 * np.pi),
    color="white",
    marker="o",
    markersize=2,
    linewidth=1,
    label="Optimizer Path",
)
axes[2].scatter(
    res.x[0] % (2 * np.pi),
    res.x[1] % (2 * np.pi),
    color="red",
    s=100,
    zorder=5,
    label="Minimum Found",
)
axes[2].set_title(f"3. Energy Valley Slice (Min = {res.fun:.4f})")
axes[2].set_xlabel("Parameter θ[0] (rad)")
axes[2].set_ylabel("Parameter θ[1] (rad)")
axes[2].legend(loc="upper right")

plt.tight_layout()
plt.show()