import os
import numpy as np
import matplotlib.pyplot as plt

# STEP 1: data (check these against the board)
S1 = "AGCTAAGATC"
S2 = "CGCTACAACTGGTAC"
T = "CATGCTAATCCGTACTGTAACACG"
bases = "ATCG"
WIN = 15          # window size
ZERO = 0.001      # replaces 0 (like the board)

# STEP 2: transition matrix = count of pair / count of first letter
def transition_matrix(seq):
    h = np.zeros((4, 4))
    for a, b in zip(seq, seq[1:]):
        h[bases.index(a), bases.index(b)] += 1
    rows = h.sum(axis=1, keepdims=True)
    return np.divide(h, rows, out=np.zeros_like(h), where=rows > 0)

P1 = transition_matrix(S1)
P2 = transition_matrix(S2)
print("P1 (rows/cols = A T C G):\n", np.round(P1, 2))
print("P2 (rows/cols = A T C G):\n", np.round(P2, 2))

# STEP 3: LLM = log2(P1 / P2), zeros -> 0.001
A = np.where(P1 == 0, ZERO, P1)
B = np.where(P2 == 0, ZERO, P2)
llm = np.log2(A / B)
print("LLM:\n", np.round(llm, 2))

# STEP 4: W1..W10 = sum of LLM of each pair in the window
W = []
for i in range(len(T) - WIN + 1):
    w = T[i:i + WIN]
    vals = [llm[bases.index(a), bases.index(b)] for a, b in zip(w, w[1:])]
    W.append(sum(vals))
    print(f"W{i+1} [{w}] = {sum(vals):.2f}")

# STEP 5: best window
best = int(np.argmax(W))
print(f"Best: W{best+1} = {T[best:best+WIN]} (score {W[best]:.2f})")

# STEP 6: simple dot chart, saved in the lab10 folder
x = list(range(1, len(W) + 1))
colors = ["green" if i == best else "steelblue" for i in range(len(W))]
plt.scatter(x, W, c=colors, s=80)
for xi, v in zip(x, W):
    plt.text(xi, v, f"{v:.1f}", ha="center", va="bottom")
plt.xticks(x, [f"W{i}" for i in x])
plt.axhline(0, color="black", linewidth=0.8)
plt.xlabel("Window")
plt.ylabel("Score")
plt.title("Window scores W1-W10 (green = best)")
folder = os.path.dirname(os.path.abspath(__file__))
plt.savefig(os.path.join(folder, "chart.png"), dpi=150, bbox_inches="tight")
plt.show()