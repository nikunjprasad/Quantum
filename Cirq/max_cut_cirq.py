import cirq
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
from scipy.optimize import minimize
import sympy

print("Enter Nodes of graph:-",)
n=int(input())
graph=nx.erdos_renyi_graph(n,p=0.6,seed=42)
qubits=cirq.LineQubit.range(n)

def build_cirq_qaoa(graph,qubits,p_layers):
    circuit=cirq.Circuit()
    gammas=sympy.symbols(f"gamma_0:{p_layers}")
    betas=sympy.symbols(f"beta_0:{p_layers}")
    circuit.append(cirq.H.on_each(*qubits))
    for layer in range(p_layers):
        for u,v in graph.edges():
            circuit.append(cirq.ZZPowGate(exponent=-gammas[layer]/np.pi)(qubits[u],qubits[v]))
        for q in qubits:
            circuit.append(cirq.rx(2*betas[layer])(q))
    circuit.append(cirq.measure(*qubits,key="result"))
    return circuit,list(gammas)+list(betas)

def maxcut_score(bitstring,graph):
    cut_count=0
    for u,v in graph.edges():
        if bitstring[u]!=bitstring[v]:
            cut_count+=1
    return cut_count

p=2 
circuit,param_symbols=build_cirq_qaoa(graph,qubits,p)
simulator=cirq.Simulator()
score_history=[]

def objective(params):
    resolver=cirq.ParamResolver(dict(zip(param_symbols,params)))
    samples=simulator.run(circuit,resolver,repetitions=1024).measurements["result"]
    total_cut=sum(maxcut_score("".join(map(str,row)),graph) for row in samples)
    average_cut=total_cut/1024
    score_history.append(average_cut)
    return -average_cut

np.random.seed(42)
init_params=np.random.uniform(0,np.pi,2*p)
res=minimize(objective,init_params,method="COBYLA")

best_resolver=cirq.ParamResolver(dict(zip(param_symbols,res.x)))
final_samples=simulator.run(circuit,best_resolver,repetitions=2048).measurements["result"]

bitstring_counts={}
for row in final_samples:
    bs="".join(map(str,row))
    bitstring_counts[bs]=bitstring_counts.get(bs,0)+1

best_bitstring=max(bitstring_counts,key=bitstring_counts.get)
best_score=maxcut_score(best_bitstring,graph)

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


top_items = sorted(bitstring_counts.items(), key=lambda x: x[1], reverse=True)[
    :10
]
labels = [f"{bs}\n(cut={maxcut_score(bs, graph)})" for bs, _ in top_items]
values = [count / 2048 * 100 for _, count in top_items]
bar_colors = [
    "#2ca02c" if maxcut_score(bs, graph) == best_score else "#7f7f7f"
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

                