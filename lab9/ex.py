import os
import numpy as np
import matplotlib.pyplot as plt

# STEP 1: data
seqs = ["AGTCTA", "GTCAAG", "TCTAGC", "ACATCC", "GTCAAT"]
S = "ACTGCTGACA"
bases = "ATCG"
L, N = 6, 5
MINUS_INF = -60            # the teacher replaces -inf with -60

# STEP 2: PFM
pfm = np.zeros((4, L), dtype=int)
for s in seqs:
    for j, ch in enumerate(s):
        pfm[bases.index(ch), j] += 1
print("PFM:\n", pfm)

# STEP 3: PWM
pwm = pfm / N
print("PWM:\n", pwm)

# STEP 4: LLM = ln(p / 0.25), then -inf -> -60
with np.errstate(divide="ignore"):
    llm = np.log(pwm / 0.25)
llm[np.isinf(llm)] = MINUS_INF
print("LLM:\n", np.round(llm, 2))

# STEP 5: Sw1..Sw5 = sum of LLM values of each window
scores = []
for i in range(len(S) - L + 1):
    w = S[i:i + L]
    vals = [llm[bases.index(ch), j] for j, ch in enumerate(w)]
    sc = sum(vals)
    scores.append(sc)
    terms = " + ".join(f"({v:.2f})" for v in vals)
    print(f"Sw{i+1} [{w}] = {terms} = {sc:.2f}")

# STEP 6: best window
best = int(np.argmax(scores))
print(f"Best: Sw{best+1} = {S[best:best+L]} (score {scores[best]:.2f})")

# STEP 7: bar chart, saved in the lab9 folder
labels = [f"Sw{i+1}\n{S[i:i+L]}" for i in range(len(scores))]
colors = ["green" if i == best else "steelblue" for i in range(len(scores))]
bars = plt.bar(labels, scores, color=colors)
for b, v in zip(bars, scores):
    plt.text(b.get_x() + b.get_width() / 2, v, f"{v:.2f}",
             ha="center", va="top" if v < 0 else "bottom")
plt.axhline(0, color="black", linewidth=0.8)
plt.ylabel("Score")
plt.title("Score of each window (green = best)")
folder = os.path.dirname(os.path.abspath(__file__))
plt.savefig(os.path.join(folder, "chart.png"), dpi=150, bbox_inches="tight")
plt.show()