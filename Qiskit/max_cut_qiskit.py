import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit import ParameterVector
from qiskit_aer import AerSimulator
from scipy.optimize import minimize

print("Enter Nodes of graph:-",)
n=int(input())

graph=nx.erdos_renyi_graph(n,p=0.6,seed=42)

def build_qaoa_circuit(graph,p_layers):
    num_qubits=len(graph.nodes)
    qc=QuantumCircuit(num_qubits)

    gammas=ParameterVector("y",p_layers)
    betas=ParameterVector("B",p_layers)

    qc.h(range(num_qubits))

    for layer in range(p_layers):
        for u,v in graph.edges():
            qc.rzz(-gammas[layer],u,v)
        for qubit in range(num_qubits):
            qc.rx(2*betas[layer],qubit)
    qc.measure_all()
    return qc

def maxcut_score(bitstring,graph):
    bits=bitstring[::-1]
    cut_count=0
    for u,v in graph.edges():
        if bits[u]!=bits[v]:
            cut_count+=1
    return cut_count

p=2
qc_template=build_qaoa_circuit(graph,p)
simulator=AerSimulator()
score_history=[]

def objective(params):
    bound_qc=qc_template.assign_parameters(params)
    counts=simulator.run(bound_qc,shots=1024).result().get_counts()
    total_score=0
    for bitstring,count in counts.items():
        total_score+=maxcut_score(bitstring,graph)*count
    average_cut=total_score/1024
    score_history.append(average_cut)
    return -average_cut

init_params=np.random.uniform(0,np.pi,2*p)

res=minimize(objective,init_params,method="COBYLA")

final_qc=qc_template.assign_parameters(res.x)
final_counts=simulator.run(final_qc,shots=2048).result().get_counts()

ordered_counts = {bs[::-1]: count for bs, count in final_counts.items()}
best_bitstring=max(final_counts,key=final_counts.get)[::-1]
best_score = maxcut_score(best_bitstring[::-1], graph)
fig, axes = plt.subplots(1, 3, figsize=(18, 5))


axes[0].plot(score_history, color="#1f77b4", linewidth=2)
axes[0].axhline(
    best_score,
    color="#2ca02c",
    linestyle="--",
    label=f"Max Found ({best_score})",
)
axes[0].set_title("1. Classical Optimizer Progress")
axes[0].set_xlabel("Optimization Step")
axes[0].set_ylabel("Average Cut Edges")
axes[0].legend()
axes[0].grid(alpha=0.3)


top_items = sorted(ordered_counts.items(), key=lambda x: x[1], reverse=True)[
    :10
]
labels = [
    f"{bs}\n(cut={maxcut_score(bs[::-1], graph)})" for bs, _ in top_items
]
values = [count / 2048 * 100 for _, count in top_items]
bar_colors = [
    "#2ca02c" if maxcut_score(bs[::-1], graph) == best_score else "#7f7f7f"
    for bs, _ in top_items
]

axes[1].bar(labels, values, color=bar_colors)
axes[1].set_title("2. Final Measurement Probabilities (Top 10)")
axes[1].set_ylabel("Probability (%)")
axes[1].tick_params(axis="x", rotation=45)
axes[1].grid(axis="y", alpha=0.3)


pos = nx.spring_layout(graph, seed=42)


node_colors = [
    "#4da6ff" if best_bitstring[i] == "0" else "#ff704d" for i in graph.nodes()
]


cut_edges = [
    (u, v) for u, v in graph.edges() if best_bitstring[u] != best_bitstring[v]
]
uncut_edges = [
    (u, v) for u, v in graph.edges() if best_bitstring[u] == best_bitstring[v]
]

nx.draw_networkx_nodes(
    graph,
    pos,
    ax=axes[2],
    node_color=node_colors,
    node_size=700,
    edgecolors="black",
)
nx.draw_networkx_labels(graph, pos, ax=axes[2], font_weight="bold")


nx.draw_networkx_edges(
    graph,
    pos,
    ax=axes[2],
    edgelist=cut_edges,
    edge_color="#2ca02c",
    width=3,
    label="Cut Edge",
)
nx.draw_networkx_edges(
    graph,
    pos,
    ax=axes[2],
    edgelist=uncut_edges,
    edge_color="#b0b0b0",
    style="dashed",
    width=1.5,
    label="Uncut Edge",
)

axes[2].set_title(f"3. Winning Split: {best_bitstring} (Cut = {best_score})")
axes[2].axis("off")

plt.tight_layout()
plt.show()