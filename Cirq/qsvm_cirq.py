import cirq
import matplotlib.pyplot as plt
import numpy as np
import sympy
from sklearn.datasets import make_classification
from sklearn.preprocessing import MinMaxScaler
from sklearn.svm import SVC

n_qubits = int(input("Enter number of qubits (minimum 2):- "))
X, y = make_classification(
    n_samples=30,
    n_features=n_qubits,
    n_informative=n_qubits,
    n_redundant=0,
    n_clusters_per_class=1,
    random_state=42,
)
scaler=MinMaxScaler(feature_range=(0,np.pi))
X=scaler.fit_transform(X)

qubits=cirq.LineQubit.range(n_qubits)
x_syms=sympy.symbols(f"x0:{n_qubits}")

def build_cirq_feature_map(qubits,syms,reps):
    num_qubits = len(qubits)
    circuit = cirq.Circuit()
    for _ in range(reps):
        circuit.append([cirq.H(q) for q in qubits])
        circuit.append([cirq.rz(2 * syms[i]).on(qubits[i]) for i in range(num_qubits)])
        for i in range(num_qubits):
            for j in range(i + 1, num_qubits):
                circuit.append(cirq.CNOT(qubits[i], qubits[j]))
                circuit.append(cirq.rz(2 * (np.pi - syms[i]) * (np.pi - syms[j])).on(qubits[j]))
                circuit.append(cirq.CNOT(qubits[i], qubits[j]))
    return circuit

fm_circuit=build_cirq_feature_map(qubits,x_syms,reps=2)
simulator=cirq.Simulator()

def get_cirq_statevector(point):
    resolver=cirq.ParamResolver({f"x{i}": point[i] for i in range(n_qubits)})
    result=simulator.simulate(fm_circuit,param_resolver=resolver)
    return result.final_state_vector

def compute_cirq_kernel_matrix(X1,X2):
    states1=np.array([get_cirq_statevector(p) for p in X1])
    states2=np.array([get_cirq_statevector(p) for p in X2])
    overlaps=np.abs(states1@states2.conj().T)**2
    return overlaps

K_train=compute_cirq_kernel_matrix(X,X)

qsvm=SVC(kernel="precomputed")
qsvm.fit(K_train,y)

grid_res = 30
x0_grid = np.linspace(0, np.pi, grid_res)
x1_grid = np.linspace(0, np.pi, grid_res)
xx, yy = np.meshgrid(x0_grid, x1_grid)
grid_points = np.full((grid_res * grid_res, n_qubits), np.pi / 2)
grid_points[:, 0] = xx.ravel()
grid_points[:, 1] = yy.ravel()

K_grid = compute_cirq_kernel_matrix(grid_points, X)
Z = qsvm.decision_function(K_grid).reshape(xx.shape)

fig, axes = plt.subplots(1, 3, figsize=(18, 5))

axes[0].scatter(X[y == 0, 0], X[y == 0, 1], color="#1f77b4", s=60, label="Class 0")
axes[0].scatter(X[y == 1, 0], X[y == 1, 1], color="#ff7f0e", s=60, label="Class 1")
axes[0].set_title("1. Scaled Input Dataset")
axes[0].set_xlabel("Feature x[0] (rad)")
axes[0].set_ylabel("Feature x[1] (rad)")
axes[0].legend()
axes[0].grid(alpha=0.3)

im = axes[1].imshow(K_train, cmap="viridis", origin="lower")
plt.colorbar(im, ax=axes[1], label="Overlap Probability |<Φ(x_j)|Φ(x_i)>|²")
axes[1].set_title("2. Quantum Kernel Matrix (Cirq)")
axes[1].set_xlabel("Sample Index j")
axes[1].set_ylabel("Sample Index i")

contour = axes[2].contourf(xx, yy, Z, levels=25, cmap="RdBu_r", alpha=0.8)
plt.colorbar(contour, ax=axes[2], label="Decision Score")
axes[2].contour(xx, yy, Z, levels=[0], colors="black", linewidths=2)
axes[2].scatter(X[y == 0, 0], X[y == 0, 1], color="#1f77b4", edgecolors="k", s=60)
axes[2].scatter(X[y == 1, 0], X[y == 1, 1], color="#ff7f0e", edgecolors="k", s=60)
axes[2].set_title(f"3. QSVM Decision Boundary (Acc = {qsvm.score(K_train, y)*100:.1f}%)")
axes[2].set_xlabel("Feature x[0] (rad)")
axes[2].set_ylabel("Feature x[1] (rad)")

plt.tight_layout()
plt.show()

